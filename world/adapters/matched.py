"""Replay both native games with and without host, on an idle Metal Mac."""
import base64, argparse, contextlib, hashlib, importlib.util, io, json, os, shutil, signal, subprocess, sys, tempfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'games'))
import bench as house
spec=importlib.util.spec_from_file_location('marble',HERE/'comparison/bench.py')
marble=importlib.util.module_from_spec(spec)
spec.loader.exec_module(marble)
engine=HERE.parent/'engine'

def env(mode,record=None,audit=False):
    for k in tuple(os.environ):
        if k.startswith('ASPECT_'):os.environ.pop(k,None)
    os.environ.update(ASPECT_HARD_RAYS=str(int(mode in ('ray','owner','native_ray'))),
        ASPECT_LIVE_OWNER=str(int(mode=='owner')),ASPECT_FULL_MATERIALS=str(int(mode=='old')),
        ASPECT_LIVE_SPECIALIZE=str(int(mode in ('simple','both','ray','owner'))),
        ASPECT_LIVE_SKIP_DARK='0',ASPECT_LIVE_PACK_DARK=str(int(mode in ('pack','both'))))
    if audit:os.environ['ASPECT_AUDIT_STORE']='1'
    if record:
        record.mkdir()
        os.environ['ASPECT_RECORD_POSES']=str(record)

def verify_route(mode,metrics):
    # Use the same optical checks on timed, isolated and audited deliveries.
    hard=mode in ('ray','owner','native_ray')
    if not metrics or any(m['maps'] or m['hard']!=hard or m['owner']!=(mode=='owner') or
                          (hard and not m['enhanced']) for m in metrics):
        raise ValueError('unexpected native optical route')

def summarize(label,rows,t,metrics,action=(),rss=0,device=0):
    def q(x):return np.round([np.mean(x),*np.percentile(x,[50,95,99],method='higher')],4).tolist()
    print(label,'mean p50 p95 p99',q(t),'fps',round(1000/np.mean(t),3),'after first',q(t[1:]),
          'first',round(t[0],3),'action',q(action) if action else [],'rss/rd MB',rss/1e6,device/1e6)
    if metrics and 'core_ms' in metrics[-1]:
        def m(k):return np.array([x.get(k,0) for x in metrics[1:]])
        print('steady', {k:round(float(m(k).mean()),5) for k in
            'translate_ms bridge_ms load_ms parse_ms core_ms submit_ms render_ms gpu_ms simple_draws draws reused_materials enhanced'.split()},
            'other',round(np.mean(t[1:]-m('translate_ms')-m('bridge_ms')),4),
            'peak RSS/Metal',max(m('rss_bytes'))/1e6,max(m('metal_bytes'))/1e6)
    print(flush=True)

def inspect(exe,packet,poses,where,frame,repeats):
    # Repeat the *same* old prefix with no shader or pose change. Keep only
    # two transient stores and report exact differences against the first.
    env('old')
    first=None
    seen=set()
    from PIL import Image
    def compare(a,i):
        nonlocal first
        key=base64.b64encode(hashlib.sha256(a).digest()).decode()
        print('inspection',frame,i,key,flush=True)
        if first is None:first=a
        if key in seen:return
        seen.add(key)
        y,x=np.nonzero((first!=a).any(2))
        if len(x):
            left=first[y,x].astype(int)
            right=a[y,x].astype(int)
            diff=abs(left-right)
            j=diff.max(1).argmax()
            print('changed',len(x),'peak',diff.max(),'at xy',x[j],y[j],left[j],right[j],
                  'box',x.min(),y.min(),x.max(),y.max(),flush=True)
    for i in range(repeats):
        path=where/'selected.rgba'
        subprocess.run([exe,engine,packet/'scene.json',poses,str(frame+1),str(frame),path],
                       check=True,stdout=subprocess.DEVNULL)
        a=np.fromfile(path,dtype=np.uint8).reshape(2160,3840,4)
        path.unlink()
        compare(a,i)
    for path in where.glob(f'audit*/{frame:04d}-aspect.png'):
        with Image.open(path) as im:compare(np.array(im.convert('RGBA')),path.parent.name)
    if len(seen)==1:print('No within-policy variation reproduced in this prefix sample.')

def run(game,tmp,exe,modes,rounds,probe,compare_frame=None):
    first=None
    store_failures=[]
    project=None
    if game=='house':
        project=house.play.setup(tmp,qa=True)
        house.play.SAMPLES=() if probe is None else (probe,)
    def integrated(mode,label,audit=False):
        nonlocal first
        poses=tmp/(label+'poses') if audit else None
        env(mode,poses,audit)
        start=marble.power()
        if game=='house':
            with contextlib.redirect_stdout(io.StringIO()) as receipt:
                rows=house.run(project,tmp/label,'original' if mode=='godot' else
                           'hard' if os.environ['ASPECT_HARD_RAYS']=='1' else 'aspect',False,audit)
            if house.fingerprint(rows)!='cb47284c1cd44f71f1dd7659757c83cbebc66818a77c160d2a24c6084bf1653e':
                raise ValueError('changed house')
            packet=Path(rows[-1].get('packet',''))
            times=np.array([r['us']/1000 for r in rows])
            action=[r['action']/1000 for r in rows if r['action']]
            rss=0 if audit else json.loads(receipt.getvalue())["peak_rss"]
            device=max(r['rd'] for r in rows)
            print('drain',np.mean([r['drain_us'] for r in rows[1:]])/1000)
        else:
            a=SimpleNamespace(game=None,godot=None,cache=house.play.GDIR,offscreen=True,movie=False,
                              hard_rays=os.environ['ASPECT_HARD_RAYS'])
            data,_=marble.run(a,tmp,'original' if mode=='godot' else 'native',label)
            if first:marble.compare(first,data,False)
            else:first=data
            rows=data['rows']
            packet=Path(data['packet'])
            times=np.array([r['interval_us']/1000 for r in rows])
            action=[r['action_us']/1000 for r in rows if r['action']]
            rss=data['rss']
            device=max(r['device'] for r in rows)
            if len(rows)!=321 or rows[-1]['gems']!=1 or data['render_scale']!=1 or data['msaa']!=0:raise ValueError('changed Marble')
            print('level',data['level_us']/1000)
        end=marble.power()
        print(game,label,start,end,'POWER CHANGE' if start!=end else '',flush=True)
        metrics=[r.get('metrics',{}) for r in rows]
        if mode!='godot':verify_route(mode,metrics)
        if not audit:
            summarize(label,rows,times,metrics,action,rss,device)
            return
        fs=[int(m['frame']) for m in metrics]
        if fs!=list(range(fs[0],fs[-1]+1)):raise ValueError(('non-contiguous generation',fs[:8]))
        print('recorded indices',fs[0],fs[-1],flush=True)
        return packet,poses,fs,metrics

    def isolated(mode,record,audit):
        env(mode,audit=audit)
        packet,poses,fs,metrics=record
        start=marble.power()
        output=subprocess.check_output([exe,engine,packet/'scene.json',poses,str(fs[-1]+1)],text=True)
        rows=[json.loads(x) for x in output.splitlines() if x.startswith('{')]
        selected=[rows[i] for i in fs]
        mm=[r['metrics'] for r in selected]
        verify_route(mode,mm)
        if audit:
            print('native trajectory and store SHA256',
                  hashlib.sha256(''.join(m['state']+m['store'] for m in metrics).encode()).hexdigest())
            for key in ('state','store','hard','owner','maps','draws','triangles','enhanced','deformed_vertices','refits'):
                bad=[i for i,(a,b) in enumerate(zip(metrics,mm,strict=True)) if a[key]!=b[key]]
                print('standalone audit',mode,key,'differences',len(bad),bad[:8])
                if bad and key=='store':store_failures.append((mode,'standalone',len(bad)))
                elif bad:raise ValueError(key)
            return
        end=marble.power()
        print(game,'standalone',start,end,'POWER CHANGE' if start!=end else '', 'prefix',fs[0],'first core load',rows[0]['metrics']['load_ms'])
        summarize(mode,selected,np.array([r['us']/1000 for r in selected]),mm)

    records={}
    groups={}
    for m in modes:
        if m=='godot':continue
        r=records[m]=integrated(m,'audit'+m,True)
        isolated(m,r,True)
        if len(records)>1:
            prev=groups.get(bool(r[-1][0]['hard']),next(iter(records.values())))
            files=lambda p:{f.name:marble.sha(f) for f in p.iterdir() if f.suffix in ('.json','.bin','.png')}
            if files(prev[0])!=files(r[0]):raise ValueError('changed assets')
            for key in ('state','store'):
                bad=[i for i,(a,b) in enumerate(zip(prev[-1],r[-1],strict=True)) if a[key]!=b[key]]
                print('cross audit',m,key,len(bad),bad[:8],flush=True)
                if key=='state' and bad:raise ValueError('changed pose')
                if bad and prev[-1][0]['hard']==r[-1][0]['hard']:store_failures.append((m,'cross',len(bad)))
        groups.setdefault(bool(r[-1][0]['hard']),r)
    if compare_frame is not None:
        # The reported route can start after initialization poses. Replay the
        # original prefix through the chosen measured frame for both profiles.
        stores=[]
        for mode in ('simple','ray'):
            packet,poses,fs,_=records[mode]
            frame=fs[compare_frame]
            env(mode)
            dst=tmp/'compared.rgba'
            subprocess.run([exe,engine,packet/'scene.json',poses,str(frame+1),str(frame),dst],
                           check=True,stdout=subprocess.DEVNULL)
            stores.append(np.fromfile(dst,np.uint8).reshape(2160,3840,4))
            dst.unlink()
        diff=np.abs(stores[0].astype(np.int16)-stores[1])
        y,x=np.unravel_index(np.argmax(diff.max(2)),diff.shape[:2])
        print('compatibility vs hard',compare_frame,'changed pixels',np.count_nonzero(diff.any(2)),
              'peak',diff.max(),'at',x,y,'values',[img[y,x].tolist() for img in stores],flush=True)
    if probe is not None:
        packet,poses,_,_=records['old']
        inspect(exe,packet,poses,tmp,probe,8)
    if game=='marble' and 'old' in records:
        # Require exact motion within a generation and explicit recovery of
        # dynamic material factors after edits, fallback and bridge reset.
        packet,poses,_,_=records['old']
        pose=json.loads((poses/'000000.json').read_text())
        edited=json.loads(json.dumps(pose))
        for m in edited['material_overrides']:
            m.update(metallic=1,roughness=.91,emissive=[.4,.02,.01])
        states=[pose,edited,edited,pose,pose,None,edited,pose]
        def trial(simple):
            env('simple' if simple else 'old',audit=True)
            d=tmp/('edit'+str(simple))
            d.mkdir()
            for i,p in enumerate(states):
                if simple and i in (2,4):
                    p=dict(p,same_materials=True)
                    del p['material_overrides']
                (d/f'{i:06d}.json').write_text(json.dumps(p))
            raw=subprocess.check_output([exe,engine,packet/'scene.json',d,str(len(states))],text=True)
            return [json.loads(l)['metrics'] for l in raw.splitlines() if l.startswith('{')]
        a,b=trial(False),trial(True)
        if len(a)!=7 or [m['state'] for m in a]!=[m['state'] for m in b]:raise ValueError('edit pose mismatch')
        for x in (a,b):
            if len({m['store'] for m in x})!=2 or x[0]['store']==x[1]['store']:raise ValueError('edit restoration')
        if any(x['store']!=y['store'] for x,y in zip(a,b)):store_failures.append(('edit','cross'))
        print('edit/reset cross-store mismatches',sum(x['store']!=y['store'] for x,y in zip(a,b)),
              'simple draws',[m['simple_draws'] for m in b],flush=True)
    for n in range(rounds):
        for m in modes[::1 if n%2==0 else -1]:
            integrated(m,'timing'+m+str(n))
            if m!='godot':isolated(m,records[m],False)
    if store_failures:raise ValueError(('audit differences need review',store_failures))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('game',choices=['house','marble'])
    p.add_argument('--modes',nargs='+',choices=['godot','old','delta','simple','pack','both','ray','owner','native_ray'],default=['godot','simple','native_ray','ray','owner'])
    p.add_argument('--rounds',type=int,default=2)
    p.add_argument('--compare-frame',type=int,help='measure simple vs ray store differences at one reported zero-based frame')
    p.add_argument('--inspect',type=int,help='repeat an old-policy native prefix at this zero-based bridge frame')
    a=p.parse_args()
    if a.compare_frame is not None and (a.compare_frame<0 or not {'simple','ray'}.issubset(a.modes)):
        p.error('--compare-frame requires simple and ray and a nonnegative frame')
    if a.inspect is not None and ('old' not in a.modes or a.inspect<0):p.error('--inspect needs old and a nonnegative frame')
    with tempfile.TemporaryDirectory(prefix='aspect-matched-') as d:
        t=Path(d)
        exe=t/'replay'
        house.play.launch.acquire(house.play.GDIR,False,True)
        control=t/'control'
        control.mkdir()
        (control/'project.godot').write_text('config_version=5\n')
        for name in ('check_delta.gd','bridge.gd'):
            shutil.copy2(HERE/'godot/native'/name,control/name)
        check=subprocess.check_output([house.play.GDIR/house.play.launch.GODOT,'--headless','--path',control,
            '--script','res://check_delta.gd','--quit-after','2'],env=dict(os.environ,HOME=str(control)),text=True)
        if 'Material delta, edit, omission and reset passed' not in check:raise ValueError(check)
        h=hashlib.sha256()
        for f in sorted(engine.iterdir()):
            if f.suffix in ('.metal','.h','.mm'):h.update(f.name.encode()+f.read_bytes())
        print('World source',h.hexdigest(),flush=True)
        subprocess.run(['xcrun','clang++','-std=c++17','-O3','-fobjc-arc','-fobjc-arc-exceptions',
            HERE/'godot/native/replay.mm','-framework','Cocoa','-framework','Metal','-framework','MetalKit',
            '-framework','QuartzCore','-framework','ImageIO','-o',exe],check=True)
        run(a.game,t,exe,a.modes,a.rounds,a.inspect,a.compare_frame)
if __name__=='__main__':
    for sig in (signal.SIGTERM,signal.SIGHUP):signal.signal(sig,lambda *_:sys.exit(143))
    main()
