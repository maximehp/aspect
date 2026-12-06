"""Blender 4.5.2 application comparison. Runtime source overlays are disposable."""
import sys
sys.dont_write_bytecode=True
import argparse,hashlib,json,os,re,shutil,subprocess,time
from pathlib import Path
import native_host as h
from native_host import need,np,run,M,scratch,here,x,comparison
from cycles_patch import install,replace,witnesses

regular=['stock','simd','group','shift','spatial']
extra=['harvest','ordinary','rawslot']
audits=['audit','groupaudit','shiftaudit','spatialaudit']
build='ab25eae04993'
binary='ca92bd00ea0a724b77c4009dcc90272ca6e23a12a8db9828668a105ab309bffc'
source='ca63f31e8ed9d4285278d199df69301f91246f177bef6a0df9c28cdee85a9fd8'
def fingerprint(root):
    files={}
    for p in sorted(root.rglob('*')):
        need(not p.is_symlink(),'unexpected symlink in kernel tree')
        if p.is_file():files[str(p.relative_to(root))]=run.sha(p)
    return comparison.fingerprint(files)

def adapter(base,adaptive=False):
    s=replace(x.adapter(False),'bpy.ops.wm.read_factory_settings(use_empty=True)',f'''bpy.ops.wm.read_factory_settings(use_empty=True)
import _cycles
if bpy.app.build_hash.decode()!={build!r}:raise RuntimeError('wrong Blender')
_cycles.init({str(base)!r},{str(base.parent/'user')!r},True)
if sha(Path({str(base/'source/kernel/device/metal/bvh.h')!r}))!={run.sha(base/'source/kernel/device/metal/bvh.h')!r}:raise RuntimeError('overlay selection')''')
    # The group barrier assumes a 32-lane layout. The spatial prototype
    # aliases two opaque-only state arrays in the verified host. Reject
    # new hardware or kernels here until those contracts are reviewed.
    if base.name.startswith(('group','spatial')) or base.name=='rawslot':
        s=replace(s,"    if not devices: raise RuntimeError('missing Metal')",
                  "    if len(devices)!=1 or not devices[0].startswith('Apple M5 Pro'):raise RuntimeError('review device layout')")
    if adaptive:
        s=replace(s,"c.pixel_filter_type='BOX'","""c.use_adaptive_sampling=True
c.adaptive_min_samples=4
c.adaptive_threshold=.03
if c.adaptive_min_samples!=4 or abs(c.adaptive_threshold-.03)>1e-6:raise RuntimeError('adaptive settings')
c.pixel_filter_type='BOX'""")
    return s

def profile(row,s,n):
    for dispatch,name in [('integrator_intersect_shadow','shadow'),('integrator_reset','reset'),('integrator_compact_shadow_states','compact'),('integrator_init_from_camera','camera'),
                          ('integrator_intersect_closest','closest'),('integrator_shade_surface','surface'),('integrator_shade_shadow','shadeShadow')]:
        vals=re.findall(r'(?m)^'+dispatch+r'\s+(\d+)\s+(\d+)\s+\d+\s+([\d.]+)\s+[\d.]+',s)
        need(vals,'missing profile '+dispatch)
        v=np.array(vals,float).sum(0)
        row[name+'Threads']=int(v[0])
        row[name+'Dispatches']=int(v[1])
        row[name+'Ms']=1000*v[2]/n
    need(row['resetDispatches']>0 and row['resetThreads']%row['resetDispatches']==0,'reset extent')
    row['states']=row['resetThreads']//row['resetDispatches']
    row['adaptiveEvidence']=sum(int(v) for v in re.findall(r'(?m)^adaptive_sampling\w*\s+\d+\s+(\d+)',s))

def render(d,kind,level,n=4,capture=False,prof=False,seeds=(12003,),clip=None):
    samples=32 if level=='adaptive' else int(level)
    script=d/'cycles.py';script.write_text(adapter(d/kind,level=='adaptive'))
    out=d/'out'
    cmd=[x.blender,'-b','--factory-startup','--disable-autoexec','--debug-cycles','--python-exit-code','1',
         '-P',script,'--',d/'sphere',out,'--samples',str(samples),'--indices',*map(str,range(n)),'--seeds',*map(str,seeds)]
    if clip:cmd.append('--cpu')
    env=dict(os.environ,CLIP=json.dumps(clip),RATE=str(int(not capture)))
    if prof:env['CYCLES_METAL_PROFILING']='1'
    before=h.power()
    print(time.strftime('%H:%M:%S'),kind,level,n,'capture' if capture else 'rate','profile' if prof else '',clip or '',flush=True)
    t=time.time()
    proc=subprocess.run(cmd,cwd=d,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,errors='replace')
    process=1000*(time.time()-t)
    s=proc.stdout
    need(proc.returncode==0,'Blender failed '+s[-2400:]+'\n'+'\n'.join(v for v in s.splitlines() if 'error:' in v)[:1000])
    events=[json.loads(z) for z in (out/'events.jsonl').read_text().splitlines()]
    need(events[0]['inputs']==run.inputs(d/'sphere') and events[0]['build']==build,'scene/build drift')
    need(all(e.get('max_offset_error',0)<1e-5 for e in events),'object motion')
    if clip:need('Path tracing on:' in s and 'Using METAL layout.' not in s,'CPU clip')
    else:
        for mark in ('Using METAL layout.','Building mesh BLAS','Building TLAS','Path tracing on: Apple'):
            need(mark in s,'missing '+mark+' '+s[-500:])
        need(events[1]['rt']=='ON' and len(events[1]['devices'])==1,'MetalRT request')
        need(all('Apple' in v and 'Metal' in v for v in re.findall(r'Path tracing on: [^\n]+',s)),'backend changed')
    e=[v for v in events if 'wall' in v]
    need(len(e)==n*len(seeds),'frame count')
    w=np.array([v['wall'] for v in e]);count=len(w)
    if not capture:
        w[1:]=1000*np.diff([v['stop'] for v in e])
        need(np.all(w>0),'nonmonotone clock')
    trace=re.findall(r'Render time \(without synchronization\): ([.0-9e+-]+)',s)
    need(clip or len(trace)==count,'trace clock')
    mem=re.findall(r'\| Mem:[.\d]+M, Peak:([.\d]+)M',s)
    row=dict(ms=w.mean(),fps=1000/w.mean(),p50=np.percentile(w,50),p95=np.percentile(w,95),first=w[0],
             afterFirst=w[1:].mean() if count>1 else '',update=np.mean([v['update'] for v in e]),
             launchFirst=(e[0]['stop']-t)*1000,process=process,rssMB=max(v['rss'] for v in e)/1e6,
             cyclesMB=max(map(float,mem))*2**20/1e6 if mem else 0,excludingSync=1000*np.mean(np.asarray(trace,float)) if trace else '',
             power=before+'/'+h.power(),poses=count)
    sync=re.findall(r'Total time spent synchronizing data: ([.0-9e+-]+)',s)
    if sync:row['explicitSync']=1000*sum(map(float,sync))/count
    for level_name in ('scene','object'):
        bvh=re.findall(r'device_update \(build '+level_name+r' BVH[s]?\)\s+([.0-9e+-]+)s',s)
        if bvh:row[level_name+'BVH']=1000*sum(map(float,bvh))/count
    row['overlayBVH']=run.sha(d/kind/'source/kernel/device/metal/bvh.h')
    row['optimizedLog']='Using optimized kernels' in s
    if prof and not clip and '#define ASPECT_POSITIVE_OVERLAY 1' in (d/kind/'source/kernel/device/metal/bvh.h').read_text():
        from cycles_moment_patch import verify
        verify(kind,row,Path(os.environ['CYCLES_CACHE_PATH'])/'cycles')
    elif prof and not clip:
        emitted=(Path(os.environ['CYCLES_CACHE_PATH'])/'cycles/PSO_SPECIALIZED_INTERSECT.metal').read_text()
        need(('aspect_observe(' in emitted)==(kind!='stock'),'private source installation')
        need(('aspect_shift_shadow(' in emitted)==(kind in ('shift','shiftaudit','ordinary','truth')),'private shifted source')
        need(('#define ASPECT_GROUP 1' in emitted)==kind.startswith('group'),'private group source')
        need(('#define ASPECT_AUDIT 1' in emitted)==(kind.endswith('audit') or kind in ('truth','spatialtruth')),'private audit source')
        need(('#define ASPECT_SHARE 1' in emitted)==(kind.startswith('shift') or kind=='truth'),'private contraction source')
        need(('#define ASPECT_SPATIAL_RAW ' in emitted)==(kind.startswith('spatial') or kind=='rawslot'),'private spatial source')
        if kind.startswith('spatial') or kind=='rawslot':
            generic=(Path(os.environ['CYCLES_CACHE_PATH'])/'cycles/PSO_GENERIC.metal').read_text()
            for text in (generic,emitted):
                for mark in ('#define __METALRT__','ASPECT_COMPACT_COPY','int cap=min(num_states,1048576)',
                             'atomic_load_explicit(slot','atomic_store_explicit(slot'):
                    need(mark in text,'spatial source drift '+mark)
        row['specialized']=hashlib.sha256(emitted.encode()).hexdigest()
    if prof:profile(row,s,count)
    elif not clip:need('Metal path-tracing dispatch stats:' not in s,'unexpected active profiling')
    images=None
    if capture:
        row['map']=np.mean([v['convert'] for v in events if 'convert' in v])
        row['export']=np.mean([v['read'] for v in events if 'read' in v])
        images=np.stack([[np.load(out/f'{i}-{seed}.npy') for seed in seeds] for i in range(n)])
        need(np.isfinite(images).all(),'nonfinite output')
    print('process',round(process),'ms',flush=True)
    shutil.rmtree(out)
    return row,images,w

def timing(d,a,rows,save):
    for level in a.levels:
        candidates=regular+(extra if level=='8' else [])
        keys=[k for k in a.kinds if k in candidates]
        pairs={k:[] for k in keys}
        for order in ([keys,keys[::-1]] if level in ('1','8') else [keys]):
            for k in order:
                r,_,w=render(d,k,level)
                pairs[k].append((r,w))
                v=np.concatenate([t for _,t in pairs[k]])
                b=dict(r)
                for col in ('first','update','launchFirst','process','excludingSync','explicitSync','sceneBVH','objectBVH'):
                    if col in r:b[col]=np.mean([p[col] for p,_ in pairs[k]])
                for col in ('rssMB','cyclesMB'):b[col]=max(p[col] for p,_ in pairs[k])
                for j,(p,t) in enumerate(pairs[k]):b['run'+str(j+1)]=t.mean()
                b.update(poses=len(v),ms=v.mean(),fps=1000/v.mean(),p50=np.percentile(v,50),p95=np.percentile(v,95),
                         afterFirst=v.reshape(-1,4)[:,1:].mean(),power=' '.join(p['power'] for p,_ in pairs[k]))
                # Charge one observed process and overlay setup, then repeat
                # only the moving after-first cost. No cold driver claim.
                for life in (64,3600):
                    ms=(b['process']+float(rows['source-'+k]['copyPatch'])+(life-4)*b['afterFirst'])/life
                    b[f'life{life}ms']=ms;b[f'life{life}fps']=1000/ms
                rows[f'{k}-{level}']=b;save()

def rms(a):
    return np.sqrt(np.mean(np.square(a,dtype='f8')))
def compare(row,img,base,ref,scene):
    u,v=x.box[scene]
    display=x.ref.display(img);stock=x.ref.display(base)
    full,local=ref
    crop=display[:,v:v+240,u:u+240]
    h.metrics(row,display.astype('f4')-x.ref.display(full.mean(1)),crop.astype('f4')-x.ref.display(local.mean(1)))
    e=img-base;ed=display.astype('i2')-stock
    err=np.abs(ed).max(-1)
    pos=np.unravel_index(err.argmax(),err.shape)
    row.update(linearPair=hashlib.sha256(img).hexdigest(),linearRMS=rms(e),linearMotion=rms(e[1]-e[0]),
               linearPeak=abs(e).max(),linearChanged=np.any(e!=0,axis=-1).sum(),displayChanged=np.count_nonzero(err),
               displayPeak=err.max(),displaySite=' '.join(map(str,pos)) if err.max() else '',
               displayMotion=rms(ed[1]-ed[0]),displayMotionPeak=abs(ed[1]-ed[0]).max())
    for label,i,j in [('full',img,full),('local',img[:,v:v+240,u:u+240],local)]:
        d=i-j.mean(1);row[label+'Linear']=rms(d);row[label+'LinearMotion']=rms(d[1]-d[0])
    return crop.copy()

def plate(path,scene,pairs):
    from PIL import Image,ImageDraw
    path.mkdir(parents=True,exist_ok=True)
    out=Image.new('RGB',(4*240,520),'#162431')
    draw=ImageDraw.Draw(out)
    for i in range(2):
        for j,(label,pair) in enumerate(pairs):
            draw.text((j*240+5,i*260+3),f'{label}   /   pose {i}',fill='white')
            out.paste(Image.fromarray(pair[i]),(j*240,i*260+20))
    out.save(path/f'cycles-{scene}.png')

def images(d,a,rows,save):
    full=render(d,'stock',16,2,True,seeds=(7081,7082))[1]
    local=render(d,'stock',64,2,True,seeds=(7081,7082),clip=x.box[a.scene])[1]
    def split(z):return (x.ref.display(z[:,0]).astype('f4')-x.ref.display(z[:,1]))/2
    row=rows['split']={}
    h.metrics(row,split(full),split(local))
    for label,z in [('full',full),('local',local)]:
        delta=(z[:,0]-z[:,1])/2;row[label+'Linear']=rms(delta);row[label+'LinearMotion']=rms(delta[1]-delta[0])
    save()
    if a.component_table:
        import component
        component.physical(d/'host',a.scene,a.component_table,x.ref.display(full.mean(1)),x.ref.display(local.mean(1)))
    for level in a.levels:
        keys=regular+(extra if level=='8' else [])
        crops={}
        for k in ['stock']+[v for v in a.kinds if v in keys and v!='stock']:
            row,img,_=render(d,k,level,2,True,True)
            img=img[:,0]
            if k=='stock':base=img
            crops[k]=compare(row,img,base,(full,local),a.scene)
            rows[f'image-{k}-{level}']=row;save()
            del img
        if a.plate and level=='8' and 'shift' in crops and 'spatial' in crops:
            plate(a.plate,a.scene,[('Cycles 8',crops['stock']),('Shared face 8',crops['shift']),
                                  ('Spatial 8',crops['spatial']),('CPU 64 + 64',x.ref.display(local.mean(1)))])
        if level in ('8','adaptive'):
            row,img,_=render(d,'stock',level,2,True,True)
            compare(row,img[:,0],base,(full,local),a.scene)
            rows[f'image-repeat-{level}']=row;save()
            del img

def audit(d,a,rows,save):
    for k in a.kinds:
        if k not in audits:continue
        for level in a.levels:
            if level=='adaptive':continue
            row,img,_=render(d,k,level,2,True,True)
            counts=img[:,0]*int(level)
            need(np.allclose(counts,np.rint(counts),atol=.002,rtol=0),'fractional counters')
            need((counts>=0).all() and (counts[...,0]>=counts[...,1]).all() and (counts[...,1]>=counts[...,2]).all(),'invalid counters')
            total,reused,wrong=np.rint(counts).sum((0,1,2),dtype='f8').astype('i8')
            need(total==row['shadowThreads'] and reused>0,'dispatch/counter mismatch')
            row={v:row[v] for v in ('shadowThreads','shadowDispatches','resetThreads','resetDispatches','specialized')}
            row.update(total=total,reused=reused,wrong=wrong)
            if wrong:row['firstDispute']=' '.join(map(str,np.argwhere(counts[...,2]>0)[0]))
            rows[f'check-{k}-{level}']=row;save()
            del img,counts

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['warm','time','images','audit','all','check','cutout','truth','spatialtruth','repeat'])
    p.add_argument('scene',choices=['first','second'])
    p.add_argument('--table',type=Path,required=True)
    p.add_argument('--plate',type=Path)
    p.add_argument('--component-table',type=Path)
    p.add_argument('--kinds',nargs='+',choices=regular+extra+audits,default=regular+extra+audits)
    p.add_argument('--levels',nargs='+',choices=['1','8','adaptive','32'],default=['1','8','adaptive','32'])
    a=p.parse_args()
    cache=Path(os.environ.get('ASPECT_DISPOSABLE_CYCLES_CACHE',d/'cache')).resolve()
    cache.mkdir(exist_ok=True)
    for flag in ('CYCLES_METAL_PROFILING','CYCLES_METAL_DEBUG','CYCLES_DEBUG_METAL_CAPTURE_KERNEL'):
        os.environ.pop(flag,None)
    os.environ.update(CYCLES_CACHE_PATH=str(cache),XDG_CACHE_HOME=str(cache),BLENDER_USER_CACHE=str(cache),
                      BLENDER_USER_CONFIG=str(d/'prefs'),TMPDIR=str(d),TMP=str(d),TEMP=str(d),PYTHONDONTWRITEBYTECODE='1')
    root=Path(x.blender).resolve().parents[1]/'Resources/4.5/scripts/addons_core/cycles/source'
    need(run.sha(Path(x.blender))==binary,'unreviewed host scheduler binary')
    original=fingerprint(root);need(original==source,'unexpected Cycles source')
    rows={r.pop('mode'):r for r in run.read(a.table)} if a.table.exists() else {}
    x.packet(d,a.scene,False,None)
    packet=comparison.fingerprint(run.inputs(d/'sphere'));need(packet==run.read(here/f'native_{a.scene}.csv')[0]['packet'],'packet drift')
    def save():M.table(a.table,rows)
    try:
        for k in dict.fromkeys(['stock']+a.kinds+([a.action] if a.action in ('truth','spatialtruth') else ['truth','spatialtruth'] if a.action in ('all','check') else [])):
            start=time.perf_counter()
            base=d/k
            shutil.copytree(root,base/'source')
            if k in ('truth','spatialtruth'):witnesses(base,k=='spatialtruth')
            else:install(base,k)
            ms=1000*(time.perf_counter()-start)
            key='source-'+k;f=fingerprint(base/'source')
            if key in rows:need((rows[key]['packet'],rows[key]['source'])==(packet,f),'source drift')
            else:rows[key]=dict(packet=packet,source=f,copyPatch=ms)
            if k=='stock':need(f==original,'stock changed')
        if a.action=='check':print(original,packet);return
        if a.action in ('warm','all'):
            for k in a.kinds:
                render(d,k,'1',1,False,True)
        if a.action in ('time','all'):timing(d,a,rows,save)
        if a.action=='repeat':
            for level in a.levels:
                for k in a.kinds:
                    need(k in regular,'repeat accepts regular clocks')
                    rows[f'repeat-{k}-{level}']=render(d,k,level)[0]
                    save()
        if a.action in ('images','all'):images(d,a,rows,save)
        if a.action in ('audit','all'):audit(d,a,rows,save)
        for label in ('truth','spatialtruth'):
            if a.action not in (label,'all'):continue
            import cycles_truth
            r,img,_=render(d,label,'1',2,True,True)
            for i in range(2):rows[f'{label}-{i}']=cycles_truth.check(d,i,img[i,0])
            save()
        if a.action=='cutout' or (a.action=='all' and a.scene=='first' and 'shift' in a.kinds):
            # Restore the authored alpha tests only. Motion, normals and
            # direct source settings stay fixed for the fallback check.
            need(a.scene=='first','cutout uses Grey')
            orig=run.load(run.W/'assets/first/scene.json')
            path=d/'sphere/scene.json';scene=run.load(path)
            for m,o in zip(scene['materials'],orig['materials'],strict=True):m['cutoff']=o['cutoff']
            run.put(path,scene)
            for k in ['stock']+[v for v in ('shift','spatial') if v in a.kinds]:
                r,img,_=render(d,k,'1',2,True,True)
                if k=='stock':base=img
                r={v:r[v] for v in ('shadowThreads','shadowDispatches','specialized')}
                r.update(packet=comparison.fingerprint(run.inputs(d/'sphere')),linearPair=hashlib.sha256(img).hexdigest(),
                         changed=np.any(img!=base,axis=-1).sum(),peak=abs(img-base).max())
                rows['cutout-'+k]=r;save()
    finally:
        need(fingerprint(root)==original,'installed Cycles source changed')
if __name__=='__main__':sys.exit(scratch.managed(main))
