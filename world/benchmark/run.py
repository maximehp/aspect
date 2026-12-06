"""Fresh reference and timing comparison for the integrated player."""
import argparse, os, re, shutil, time
from PIL import Image
from comparison import CLOCK
from reference import (HERE,W,WORLD,Path,sys,subprocess,json,np,tempfile,need,sha,
                       load,inputs,prepare,checked,digest)
from score import rgb, read, timing, rms

MODES={
    'maps':'--bypass', 'rays':'--bypass --ray-direct',
    'return':'', 'mirror':'--bypass --reflect','both':'--reflect',
    'visible':'--occluded --reflect','local':'--near --no-reflect',
    'near':'--near','probes':'--probes','full':'--gather',
    'rough':'--near --rough 4','combined':'--near --rough 4 --ray-direct --normals --glass',
    'layered':'--layered','layeredNear':'--near --layered',
    'repair':'--near --plane-shadow --ray-direct',
    'traced':'--near --ray-donors','plane':'--near --plane-shadow',
    'allRay':'--ray-direct --ray-donors --reflect',
    'normal':'--near --normals','glass':'--near --glass',
    'optics':'--near --normals --glass','hard':'--near --ray-direct',
}
CORE=list(MODES)
LEGACY='--reflect --normals --glass --auto'
EXTRA={'legacy':LEGACY,'mapped-o1':'--mapped-o1','ordered-hard':'--hard-rays --ordered-landings','default':' '.join((WORLD/'default.args').read_text().split()),
       'accelerated':'--reflect --normals --glass --layered --ray-donors',
       'specialized':'--reflect --normals --glass --layered --ray-donors --specialize-camera',
       'query':'--reflect --normals --glass --specialize-camera --query-maps',
       'restart':'--reflect --normals --glass --specialize-camera --ray-maps',
       'practical':'--reflect --normals --glass',
       'detail':'--near --rough 4 --normals --glass'}
MODES.update(EXTRA)
for key,flag in [('cluster','--cluster'),('whole','--whole-draw')]:
    MODES[key]=MODES['default']+' '+flag

def put(p,obj):
    tmp=p.with_suffix('.new')
    tmp.write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n')
    tmp.replace(p)

def files(d):
    return {p.name:sha(p) for p in sorted(d.iterdir())
            if p.suffix in ('.mm','.metal','.h') or p.name=='build.sh'}

def build(d):
    d.mkdir(parents=True)
    src=WORLD/'engine'
    h=files(src)
    for name in h:
        shutil.copy2(src/name,d/name)
    need(h==files(d)==files(src),'source changed')
    subprocess.run(['sh',d/'build.sh'],check=True)
    put(d/'freeze.json',dict(source=h,binary=sha(d/'world')))

def power():
    return subprocess.check_output(['pmset','-g','batt'],text=True).strip()

def verify_profile(flags,log,packet=None):
    """Fail closed for named packet profiles, including untimed captures."""
    if '--mapped-o1' in flags:
        need(re.findall(r'\btransport=(\S+)',log)==['mapped-o1'] and
             'point_visibility=' not in log,'missing or conflicting mapped comparison')
        return
    if '--hard-rays' not in flags:
        return  # Legacy diagnostic switches can intentionally change the model.
    def expect(k,*values):
        got=re.findall(r'\b'+k+r'=(\S+)',log)
        need(len(got)==1 and got[0] in values,f'hard profile {k}: expected {values}, got {got}')
    expect('transport','hard-rays')
    expect('primary','raster')
    expect('point_visibility','ray-segments')
    for key in ('shadow_maps','map_draws','submitted_map_triangles'):
        expect(key,'0')
    flat=packet is not None and not (packet.get('instances') or packet.get('turns') or 'ellipses' in packet)
    masked=packet is not None and any(float(m['cutoff'])>=0 for m in packet['materials'])
    if '--no-camera-owner' in flags: expect('camera_owner','0')
    elif '--camera-owner' in flags: expect('camera_owner','1')
    elif packet is not None:
        expect('camera_owner',str(int(flat and masked)))
    else: expect('camera_owner','0','1')
    finite='sphere_samples=' in log
    binary=next((name for switch,name in [('--shadow-group','group'),('--shadow-charts','charts'),
                  ('--shadow-opaque','static-opaque')] if switch in flags),None)
    if binary: expect('binary_visibility',binary)
    elif packet is None: expect('binary_visibility','general','static-opaque')
    else:
        automatic=('nearest=ceiling' in log and not any(x in flags for x in
                   ('--dynamic-mask','--ceiling-landings','--glass-interfaces')))
        expect('binary_visibility','static-opaque' if flat and automatic and not masked and not finite else 'general')
    if '--glass-interfaces' in flags:
        expect('glass_interfaces',flags[flags.index('--glass-interfaces')+1])
    else: need('glass_interfaces=' not in log,'unexpected multi-interface path')
    glass={k:int('--glass-'+k in flags) for k in ('plain','packed','invalidate','only','count','escape')}
    glass['family']=int(flags[flags.index('--glass-family')+1]) if '--glass-family' in flags else 0
    if glass['family'] or glass['escape']: glass['plain']=1
    if any(glass.values()):
        for k,v in glass.items(): expect('glass_'+k,str(v))
    else:
        for k in glass: need('glass_'+k+'=' not in log,'unexpected glass experiment')
    if '--emitter-samples' in flags:
        expect('sphere_samples',flags[flags.index('--emitter-samples')+1])
    if any(x.startswith('--emitter-') for x in flags):
        need(finite,'missing sphere operation')
    if finite:
        expect('shared_blocker',str(int('--emitter-shared' in flags)))
        expect('emitter_opaque',str(int('--emitter-opaque' in flags)))
        expect('aperture',str(int('--emitter-aperture' in flags)))
        domain='--emitter-method' in flags and int(flags[flags.index('--emitter-method')+1])>=20
        expect('aperture_width','0' if domain else '1' if '--emitter-serial' in flags else '32' if '--emitter-aperture' in flags else '0')
        expect('emitter_classify',str(int('--emitter-classify' in flags)))
    if '--return-control' in flags:
        expect('return_control',flags[flags.index('--return-control')+1])
        expect('return_seed',flags[flags.index('--return-seed')+1] if '--return-seed' in flags else '0')
    else: need('return_control=' not in log,'unexpected conditional return')
    if '--emitter-coherent' in flags: expect('source_coherent','1')
    else: need('source_coherent=' not in log,'unexpected coherent shift')
    if '--emitter-method' in flags:
        expect('source_method',flags[flags.index('--emitter-method')+1])
        expect('source_seed',flags[flags.index('--emitter-seed')+1] if '--emitter-seed' in flags else '1')
    else: need('source_method=' not in log and 'source_seed=' not in log,'unexpected emitter method')
    if '--return-patch' in flags:
        expect('return_patch',flags[flags.index('--return-patch')+1])
    else: need('return_patch=' not in log,'unexpected approximate primary return')
    if '--surface-bounce' in flags:
        expect('surface_bounce',flags[flags.index('--surface-bounce')+1])
        expect('donor_sky',str(int('--donor-sky' in flags)))
    if '--bypass' in flags: expect('indirect','disabled')
    elif '--surface-bounce' in flags or finite: expect('indirect','sampled-first-contact')
    else: expect('indirect','approximate-six-lobe-field')
    if '--ordered-landings' in flags: expect('nearest','ordered')
    elif '--hardware-landings' in flags: expect('nearest','hardware-ties-unspecified')
    elif '--ceiling-landings' in flags: expect('nearest','ceiling')
    elif '--window-landings' in flags or '--local-landings' in flags: expect('nearest','window')
    elif flat and not finite and flags==['--hard-rays']: expect('nearest','ceiling')
    else: expect('nearest','ordered','ceiling','native-candidates')

def invoke(exe,scene,mode,n,start,out,keep=(),frames=None,*,counters=None,paths_only=False,coverage=None):
    flags=MODES[mode].split()
    # Historic experiments specify each low-level switch. Keep their optics
    # fixed when the public executable changes its ordinary profile.
    profile=[] if {'--hard-rays','--mapped-o1','--legacy-packet'} & set(flags) else ['--legacy-packet']
    args=[exe,*profile,'--scene',scene/'scene.json','--out',out,'--start',str(start),'--count',str(n),
          *flags]
    if frames is not None: args+=['--frames',frames]
    for j in keep:
        args+=['--save-frame',str(j)]
    before=power()
    t=time.monotonic()
    log=subprocess.check_output(args,text=True)
    wall=(time.monotonic()-t)*1000
    after=power()
    verify_profile(flags,log,load(scene/'scene.json') if '--hard-rays' in flags else None)
    if coverage is not None:
        coverage.extend(float(v) for v in re.findall(r'coverage_gpu_ms=([0-9.]+)',log))
    if counters is not None:
        for us in re.findall(r'domain_compile_us=([0-9.]+)',log):
            counters['domain_compile_us']=float(us)
        for k,v in re.findall(r'\b(map_draws|submitted_map_triangles)=(\d+)',log):
            counters[k]=int(v)
    need('native=3840x2160' in log and f'capture={int(bool(keep))} window=0' in log,log)
    rows=read(out/'frames.csv')
    need([int(r['frame']) for r in rows]==list(range(start,start+n)),'missing completions')
    need(sorted(p.name for p in out.glob('*.png'))==[f'{j:06d}.png' for j in sorted(keep)],'wrong stores')
    if keep:
        if paths_only:
            return {j:out/f'{j:06d}.png' for j in keep}
        return {j:rgb(out/f'{j:06d}.png') for j in keep}
    ms=lambda a,b:float(np.mean([float(r[b])-float(r[a]) for r in rows]))/1000
    clock=timing(rows)
    return dict(**clock,fps=1000/clock['mean'],launch_first=float(rows[0]['done_us'])/1000,process=wall,
                gpu=float(np.mean([float(r['gpu_ms']) for r in rows])),
                update=ms('begin_us','updated_us'),encode=ms('updated_us','submitted_us'),
                wait=ms('submitted_us','done_us'),metal=max(int(r['allocated_bytes']) for r in rows),
                rss=int(re.search(r'maxrss_bytes=(\d+)',log)[1]),power=[before,after],
                device=next(l.split(' native=')[0] for l in log.splitlines() if 'native=' in l),
                interval_receipt=sha(out/'frames.csv'))

def tile(e):
    # Disjoint native 120 squares. Preserve whole-frame RMS as a separate quantity.
    return np.sqrt(np.square(e.reshape(-1,18,120,32,120,3),dtype='f4').mean((0,2,4,5),dtype='f8'))

def worst(t):
    y,x=map(int,np.unravel_index(t.argmax(),t.shape))
    return [float(t[y,x]),120*x,120*y]

def pair_rms(e):
    return [rms(e),rms(e[1]-e[0])]

def measure(c,refs,base=None):
    c=c.astype('i2')
    e=c-refs[0]
    delta=e[1]-e[0]
    result=dict(rgb=[digest(x.astype('u1')) for x in c],rms=pair_rms(e),
                draws=[pair_rms(c-r) for r in refs[1:]],bias=float(e.mean()),
                peak=[int(np.abs(x).max()) for x in (e,delta)])
    tiles=[tile(e),tile(delta)]
    result['worst']=list(map(worst,tiles))
    if base is not None:
        result['vs_maps']=[dict(max_loss=worst(t-b),max_gain=worst(b-t),
                                worse=int((t>b).sum())) for t,b in zip(tiles,base)]
    return result,tiles

def panel(path,c,r,xy):
    x,y=xy
    a,b=[z[:,y:y+120,x:x+120].astype('i2') for z in (c,r)]
    amp=lambda z:np.clip(128+4*z,0,255)
    delta=lambda z:z[1]-z[0]
    grid=[np.hstack((a[k],b[k],amp(a[k]-b[k]))) for k in (0,1)]
    grid.append(np.hstack([amp(delta(z)) for z in (a,b,a-b)]))
    Image.fromarray(np.vstack(grid).astype('u1')).save(path)

def changes(scene,n):
    f=load(scene/'frames.json')[:n]
    need(len(f)==n,'short sequence')
    groups=[['eye','forward','right','up'],['offsets'],['tint'],
            ['lights','ambient'] if 'lights' in f[0] else ['light','power','light2','power2','ambient']]
    counts=[sum(any(a[k]!=b[k] for k in g) for a,b in zip(f,f[1:])) for g in groups]
    need(min(counts)==n-1,'stationary family')
    return counts

def main():
    p=argparse.ArgumentParser()
    p.add_argument('op',choices=['build','reference','rates','quality','repeat'])
    p.add_argument('scratch',type=Path)
    p.add_argument('--scene',type=Path)
    p.add_argument('--out',type=Path)
    p.add_argument('--pairs',nargs='+',type=int,default=[0,31])
    p.add_argument('--modes',nargs='+',choices=MODES,default=['default','ordered-hard','mapped-o1'])
    p.add_argument('--count',type=int,default=64)
    p.add_argument('--spp',type=int,default=16)
    a=p.parse_args()
    tmp=a.scratch.resolve()
    d=tmp/'build'
    if a.op=='build':
        build(d)
        return
    scene=a.scene.resolve()
    cache=lambda i:tmp/f'{scene.name}{i}.npy'
    if a.op=='reference':
        for i in a.pairs:
            prepare(scene,i,cache(i),a.spp)
        return
    exe=d/'world'
    frozen=load(d/'freeze.json')
    need(frozen==dict(source=files(d),binary=sha(exe)),'changed build')
    hashes=inputs(scene)
    ids=[k for i in a.pairs for k in (i,i+1)]
    need(min(ids)>=0 and len(set(ids))==len(ids) and max(ids)<a.count,'pair order')
    conf=dict(clock=CLOCK,scene=scene.name,inputs=hashes,build=frozen,changes=changes(scene,a.count),
              count=a.count,pairs=a.pairs,flags={k:MODES[k] for k in a.modes})
    a.out.mkdir(parents=True,exist_ok=True)
    path=a.out/(scene.name+'.json')
    data=load(path) if path.exists() else dict(config=conf,rates={},quality={},repeat={},refs={})
    need(data['config']==conf,'refusing mixed runs')
    put(path,data)
    refs={}
    base={}
    if a.op=='quality':
        for i in a.pairs:
            x,m=checked(cache(i),hashes,i)
            refs[i]=x
            noise=(x[1].astype('i2')-x[2])*.5
            rec=dict(manifest=m,noise=pair_rms(noise))
            need(data['refs'].setdefault(str(i),rec)==rec,'reference changed')
    for k in (reversed(a.modes) if a.op=='repeat' else a.modes):
        if k in data[a.op] and not (a.op=='quality' and k=='maps'):
            continue
        print(a.op,scene.name,k,flush=True)
        with tempfile.TemporaryDirectory(dir=tmp) as t:
            root=Path(t)
            if a.op!='quality':
                data[a.op][k]=invoke(exe,scene,k,a.count,0,root/'run')
            else:
                images=invoke(exe,scene,k,max(ids)+1,0,root/'cap',ids)
                scores={}
                for i in a.pairs:
                    c=np.stack([images[i],images[i+1]])
                    result,tiles=measure(c,refs[i],None if k=='maps' else base.get(i))
                    if k=='maps':
                        base[i]=tiles
                    if k in ('near','combined','return'):
                        cold=invoke(exe,scene,k,2,i,root/f'cold{i}',[i,i+1])
                        diff=np.stack(list(cold.values())).astype('i2')-c
                        result['cold']=[dict(pixels=int(np.any(z!=0,axis=2).sum()),
                                             peak=int(np.abs(z).max())) for z in diff]
                    if k=='combined':
                        for j,(_,x,y) in enumerate(result['worst']):
                            if j and [x,y]==result['worst'][0][1:]: continue
                            panel(a.out/f'{scene.name}-{i}-{j}.png',c,refs[i][0],(x,y))
                    scores[str(i)]=dict(result,tiles=[t.round(4).tolist() for t in tiles])
                need(data['quality'].setdefault(k,scores)==scores,'capture changed')
            need(inputs(scene)==hashes and files(d)==frozen['source'],'changed operands')
            put(path,data)
if __name__=='__main__':
    main()
