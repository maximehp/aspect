"""Replay portable current-state samples through the official Godot player on macOS."""
import signal, argparse, struct, csv, hashlib, json, math, os, platform, re, subprocess, time, uuid, tempfile, shutil
from pathlib import Path
from contextlib import contextmanager

ROOT = Path(__file__).resolve().parent
PLAYER = ROOT / 'player'
LOCK = Path('/tmp/aspect-world-gpu-slot')
CAP = [*range(8),31,32,33,47,48,49]

def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

@contextmanager
def slot():
    owner = 'Godot '+str(uuid.uuid4())
    LOCK.mkdir()
    token = LOCK/'owner'
    token.write_text(owner)
    try:
        yield
    finally:
        if token.read_text() == owner:
            token.unlink()
            LOCK.rmdir()

def stats(values):
    a = sorted(values)
    return dict(n=len(a),mean_ms=sum(a)/len(a),p95_ms=a[math.ceil(.95*len(a))-1],
                p99_ms=a[math.ceil(.99*len(a))-1],max_ms=a[-1],late=sum(t>25/6 for t in a))

def summary(rows):
    start = rows[0]['begin_us']
    intervals = [(r['done_us']-(rows[j-1]['done_us'] if j else start))/1000 for j,r in enumerate(rows)]
    out = dict(interval=stats(intervals),hz=1000*len(rows)/sum(intervals),first_ms=intervals[:2])
    for label,a,b in [('update','begin_us','updated_us'),('force_draw','updated_us','submitted_us'),
                      ('drain','submitted_us','done_us'),('request','begin_us','done_us')]:
        out[label] = stats([(r[b]-r[a])/1000 for r in rows])
    if len(rows)>1: out['after_first'] = stats(intervals[1:])
    return out

def indices(s):
    return [int(x) for x in s.split(',')]

def mesh_lod(project,threshold):
    """Install Godot's own simplifier only in the disposable competitor."""
    if not math.isfinite(threshold) or threshold<=0 or threshold>1024:
        raise ValueError('mesh LOD threshold must be in (0,1024]')
    path=project/'main.gd'
    src=path.read_text()
    changes=[
        ('\tvar total = 0\n',
         f'\tview.mesh_lod_threshold = {threshold!r}\n'
         '\tvar lod_start = Time.get_ticks_usec()\n'
         '\tvar levels = 0\n\tvar reduced = 0\n\tvar generate_us = 0\n\tvar total = 0\n'),
        ('\t\tinstance.mesh = ArrayMesh.new()\n\t\tinstance.mesh.add_surface_from_arrays(Mesh.PRIMITIVE_TRIANGLES,arrays)',
         '\t\tvar src = ImporterMesh.new()\n'
         '\t\tsrc.add_surface(Mesh.PRIMITIVE_TRIANGLES,arrays)\n'
         '\t\tvar begin_lod = Time.get_ticks_usec()\n'
         '\t\tsrc.generate_lods(60.0,25.0,[])\n'
         '\t\tgenerate_us += Time.get_ticks_usec()-begin_lod\n'
         '\t\tvar n = src.get_surface_lod_count(0)\n'
         '\t\tlevels += n\n\t\tif n > 0: reduced += 1\n'
         '\t\tinstance.mesh = src.get_mesh()'),
        ('\tassert(file.get_position() == file.get_length())',
         '\tprint("lod_draws=",reduced," levels=",levels," threshold=",view.mesh_lod_threshold," generate_us=",generate_us," mesh_setup_us=",Time.get_ticks_usec()-lod_start)\n'
         '\tassert(file.get_position() == file.get_length())')]
    for old,new in changes:
        if src.count(old)!=1: raise ValueError('review mesh LOD adapter')
        src=src.replace(old,new)
    path.write_text(src)

def command(*args):
    return subprocess.check_output(args,text=True).strip()

def batch(log,poses,out,rows,bare):
    drained=int(re.search(r'(?m)^drained_us=(\d+)',log)[1])
    distinct=None
    if not bare:
        records=list(struct.iter_unpack('<321I',(out/'witness.bin').read_bytes()))
        assert [r[0]-1 for r in records]==poses
        distinct=len(set(r[1:65] for r in records))
    assert drained>=rows[-1]['recorded_us']
    elapsed=(drained-rows[0]['begin_us'])/1000
    result=dict(drained_us=drained,elapsed_ms=elapsed,mean_ms=elapsed/len(poses),
                hz=1000*len(poses)/elapsed,distinct_grids=distinct,
                final_drain_ms=(drained-rows[-1]['recorded_us'])/1000,
                host_iteration=stats([(r['recorded_us']-r['begin_us'])/1000 for r in rows]))

    if len(poses)==1024:
        prefix=int(re.search(r'prefix_drained_us=(\d+)',log)[1])
        assert rows[63]['recorded_us']<=prefix<=rows[64]['begin_us']
        result.update(prefix_ms=(prefix-rows[0]['begin_us'])/1000/64,
                      warm_mean_ms=(drained-rows[64]['begin_us'])/1000/960)
    return result

def presentation(log,poses,out):
    copies={int(r[1]):list(map(float,r[2:])) for line in log.splitlines() if (r:=line.split()) and r[0]=='COPY'}
    shown={int(r[1]):list(map(float,r[2:])) for line in log.splitlines() if (r:=line.split()) and r[0]=='SHOWN'}
    assert set(copies)==set(poses) and 'PENDING 0' in log
    with (out/'presentation.csv').open('w') as f:
        w=csv.writer(f)
        w.writerow('frame request_s ready_s acquired_s copy_gpu_start_s copy_gpu_end_s copied_s presented_s callback_s'.split())
        for i in poses: w.writerow([i,*copies[i],*shown.get(i,['',''])])
    valid=[i for i in poses if i in shown and shown[i][0]>0]
    ts=sorted(set(shown[i][0] for i in valid))
    data=dict(requests=len(poses),callbacks=len(shown),positive=len(valid),distinct_times=len(ts),
              copy_gpu=stats([(r[4]-r[3])*1000 for r in copies.values()]))
    if valid: data['request_to_present']=stats([(shown[i][0]-copies[i][0])*1000 for i in valid])
    if len(ts)>1: data['distinct_intervals']=stats([(b-a)*1000 for a,b in zip(ts,ts[1:])])
    return data

def pack(scene, inputs, dest):
    """Transpose indexed packet draws for bulk Godot upload. Keep every triangle."""
    if inputs.get('instances'):
        raise ValueError('Godot comparison needs the equivalent expanded World packet')
    import numpy as np
    v=np.memmap(scene/'vertices.bin',dtype='<f4',mode='r').reshape(-1,8)
    ix=np.memmap(scene/'indices.bin',dtype='<u4',mode='r')
    total=0
    with dest.open('wb') as f:
        for d in inputs['draws']:
            start,n=d['first'],d['count']
            assert start==total and n%3==0
            ids=ix[start:start+n].reshape(-1,3)[:,[0,2,1]].flatten()
            lo,hi=int(ids.min()),int(ids.max())
            if hi-lo+1<=2*n:
                vertices=v[lo:hi+1]
                local=ids-lo
            else:
                keys,local=np.unique(ids,return_inverse=True)
                vertices=v[keys]
            f.write(struct.pack('<I',len(vertices)))
            for a in (vertices[:,:3],vertices[:,3:6],vertices[:,6:],local.astype('<i4')):
                f.write(a.tobytes())
            total+=n
        assert total==len(ix)

def run_locked(a, project):
    scene=a.scene.resolve()
    binary=Path(os.environ['GODOT']).resolve()
    args=[str(binary),'--path',str(project),'--rendering-method','forward_plus','--rendering-driver','metal',
          '--render-thread','safe','--audio-driver','Dummy','--log-file',str(project.parent/'godot.log')]
    if a.mode!='play': args+=['--disable-render-loop','--quit-after','10000000' if a.mode in ('present','window') else '5']
    frames=(a.frames or scene/'frames.json').resolve()
    inputs=json.loads((scene/'scene.json').read_text())
    packed=project.parent/'mesh.bin'
    start=time.monotonic()
    pack(scene,inputs,packed)
    pack_ms=(time.monotonic()-start)*1000
    args+=['--',str(scene),a.tier,a.mode,str(frames),str(packed)]
    if a.mode=='play':
        subprocess.run(args,check=True)
        return
    out=a.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    poses=a.poses or list(range(50 if a.mode=='capture' else 64))
    save=a.save or [i for i in CAP if i in poses]
    assert len(set(poses))==len(poses) and min(poses)>=0
    assert max(poses)<len(json.loads(frames.read_text()))
    if a.mode=='capture': assert save and set(save)<=set(poses)
    args += [str(out),','.join(map(str,poses))]
    if a.mode=='capture': args.append(','.join(map(str,save)))
    names={'scene.json','vertices.bin','indices.bin'}
    for m in inputs['materials']:
        names.update(m[k] for k in ('texture','mrTexture','emissiveTexture','normal') if m.get(k))
    source={p.name:digest(p) for p in sorted(project.glob('*')) if p.is_file() and not p.name.startswith('.')}
    receipt=dict(scene=scene.name,tier=a.tier,mode=a.mode,poses=poses,source=source,
                 pack_ms=pack_ms,inputs={**{n:digest(scene/n) for n in sorted(names)},"frames.json":digest(frames)},binary_sha256=digest(binary),
                 platform=platform.platform(),os=command('sw_vers'),power_before=command('pmset','-g','batt'))
    def record():
        (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    record()
    with (out/'process.log').open('w') as log:
        receipt['start_unix_ns']=time.time_ns()
        start=time.monotonic_ns()
        proc=subprocess.run(['/usr/bin/time','-l',*args],stdout=log,stderr=subprocess.STDOUT)
        receipt.update(wall_ms=(time.monotonic_ns()-start)/1e6,exit=proc.returncode)
    receipt['power_after']=command('pmset','-g','batt')
    record()
    log=(out/'process.log').read_text()
    if proc.returncode: raise RuntimeError(log[-4000:])
    if getattr(a,'mesh_lod',None) is not None:
        stats_line=re.search(r'(?m)^lod_draws=[1-9]\d* .*',log)
        if not stats_line: raise RuntimeError('missing Godot LODs\n'+log[-2500:])
        print(stats_line[0])
        print(re.search(r'(?m)^complete=.*',log)[0])
    if re.search(r'ERROR|Assertion failed|SCRIPT ERROR',log) or f'complete={len(poses)} internal=(3840, 2160)' not in log:
        raise RuntimeError(log[-4000:])
    # Emit the comparison key even when the disposable receipt goes away.
    def identity(data):
        return hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()
    adapter=''.join(f'{sha}  player/{name}\n' for name,sha in sorted(source.items()))
    key=dict(scene=scene.name,inputs=identity(receipt['inputs']),tier=a.tier,clock=a.mode,
             poses=[poses[0],poses[-1],len(poses)],order=identity(poses),native=[3840,2160],
             player=hashlib.sha256(adapter.encode()).hexdigest()[:16],
             binary=receipt['binary_sha256'],os=receipt['os'],
             device=re.search(r'(?m)^adapter=(.*?) tier=',log)[1],
             power=[receipt[k].splitlines()[0] for k in ('power_before','power_after')])
    print(json.dumps(dict(comparison=key)),flush=True)
    queued=a.mode in ('pipeline','audit','serial','bare')
    with (out/('throughput.csv' if queued else 'frames.csv')).open() as f:
        rows=[{k:int(v) for k,v in r.items()} for r in csv.DictReader(f)]
    assert [r['frame'] for r in rows]==poses
    end='recorded_us' if queued else 'done_us'
    for r in rows: assert r['begin_us']<=r['updated_us']<=r['submitted_us']<=r[end]
    assert all(x[end]<=y['begin_us'] for x,y in zip(rows,rows[1:]))
    receipt['device_bytes']=int(re.search(r'device_bytes=(\d+)',log)[1])
    receipt['peak_footprint_bytes']=int(re.search(r'(\d+)\s+peak memory footprint',log)[1])
    receipt['max_rss_bytes']=int(re.search(r'(\d+)\s+maximum resident set size',log)[1])
    if queued:
        receipt['batch']=batch(log,poses,out,rows,a.mode=='bare')
        record()
        print(json.dumps(receipt['batch']),flush=True)
        return
    receipt['script_to_first_ms']=(rows[0]['done_us']-int(re.search(r'script_start_us=(\d+)',log)[1]))/1000
    receipt['launch_to_first_ms']=receipt['script_to_first_ms']+(int(re.search(r'script_epoch_us=(\d+)',log)[1])-receipt['start_unix_ns']/1000)/1000
    if a.mode=='present':
        receipt['presentation']=presentation(log,poses,out)
    if a.mode=='capture':
        receipt['png']={str(i):digest(out/f'{i:06}.png') for i in save}
    else:
        receipt['timing']=summary(rows)
    record()
    print(json.dumps({k:receipt[k] for k in ('pack_ms','launch_to_first_ms','device_bytes','max_rss_bytes','peak_footprint_bytes','timing','presentation','png') if k in receipt}),flush=True)

def run(a, project):
    # Packing and hashing can also perturb another process's measurements.
    with slot():
        run_locked(a, project)

def interrupted(signum, _frame):
    raise SystemExit(128+signum)

if __name__=='__main__':
    for sig in (signal.SIGHUP,signal.SIGTERM):
        signal.signal(sig,interrupted)
    if not __debug__: raise RuntimeError('enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scene',type=Path)
    p.add_argument('tier',choices=['fast','quality','indirect'])
    p.add_argument('mode',choices=['rate','capture','window','present','pipeline','audit','serial','bare','play'])
    p.add_argument('output',type=Path,nargs='?',help='optional explicit export directory, otherwise discard after reporting')
    p.add_argument('--frames',type=Path,help='override packet frames.json')
    p.add_argument('--mesh-lod',type=float,help='generate Godot mesh LODs and set the viewport pixel threshold')
    p.add_argument('--poses',type=indices,help='comma-separated, unique zero-based frame indices in traversal order')
    p.add_argument('--save',type=indices,help='subset to save in capture mode')
    a=p.parse_args()
    with tempfile.TemporaryDirectory(prefix='godot-comparison-') as tmp:
        project=Path(tmp)/'player'
        if a.mode=='present':
            subprocess.run(['bash',ROOT/'present/build.sh',project],check=True)
        else:
            shutil.copytree(PLAYER,project)
        if a.mesh_lod is not None:
            if a.mode not in ('rate','capture'): p.error('mesh LOD supports rate and capture')
            mesh_lod(project,a.mesh_lod)
        if a.output is None:
            a.output=Path(tmp)/'output'
        run(a,project)
