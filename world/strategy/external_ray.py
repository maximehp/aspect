"""External finite-source screen. See EXTERNAL_RAY.md. No persistent images by default."""
import sys
sys.dont_write_bytecode=True
import math,time
from finite import (run,comparison,common,need,Path,np,Image,ImageDraw,ImageFont,log,
                    os,json,re,subprocess,shutil,argparse,scratch)
import finite,domain_scene,source_frontier as sf
ref=common.ref
protocol='799fb0e145046467a004b5c0e7ed5c5f937782cd3be9ba0eda3f7b594c463c48'
box={'town':(960,1200),'second':(480,480),'first':(1800,960),'sponza':(1800,960)}
blender=os.environ.get('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender')
def replace(s,k,v):
    need(s.count(k)==1,'review anchor '+k)
    return s.replace(k,v)

def packet(d,name,lambert,imported):
    if name=='town':finite.prepare(d)
    elif name=='second':domain_scene.prepare(d)
    else:
        src=run.W/'assets/first'
        if name=='sponza':
            import residual
            src=imported or d/'raw'
            if not imported:residual.packet(residual.fetch(d),src)
        for v in ('sphere','point'):
            p=d/v;p.mkdir()
            for k in run.inputs(src):
                (p/k).parent.mkdir(parents=True,exist_ok=True)
                shutil.copy2(src/k,p/k)
            fs=run.load(p/'frames.json')[:4]
            for i,f in enumerate(fs):
                f['ambient']=[0]*3
                f['lights']=f['lights'][:2] if name=='sponza' else [
                    dict(position=f['light'+j],power=f['power'+j]) for j in ('','2')]
                for j,l in enumerate(f['lights']):
                    l['radius']=.12+.06*j+.02*math.cos(.24*i+j) if v=='sphere' else 0
            run.put(p/'frames.json',fs)
    for v in ('sphere','point'):
        p=d/v;s=run.load(p/'scene.json')
        changed=sum(b['count']//3 for b in s['draws'] if s['materials'][b['material']]['cutoff']>=0)
        for m in s['materials']:
            m['cutoff']=-1
            m.pop('normal',None)
            if lambert:
                m.clear();m.update(base=[.7,.7,.7,1],roughness=.75,metallic=0,cutoff=-1,emissive=[0]*3,texture=None,mrTexture=None,emissiveTexture=None)
        run.put(p/'scene.json',s)
        f=run.load(p/'frames.json')[:4];run.put(p/'frames.json',f)
        if v=='sphere':
            log('packet',name,lambert,comparison.fingerprint(run.inputs(p)),
                'triangles, formerly masked',sum(b['count']//3 for b in s['draws']),changed,run.changes(p,4))
            for key in ('eye','offsets','tint','lights'):
                need(len({json.dumps(q[key]) for q in f})==4,'static '+key)

def patch(d):
    # Disposable build only, including the uncompiled full hardware branch.
    for file,old,new in [
        ('source.metal','((1-F)*a.diffuse+D*G*F)','a.diffuse'),
        ('finite.metal','L+=(inside?1.f:nl)*((1-F)*diffuse+D*G*F);','L+=(inside?1.f:nl)*diffuse;'),
        ('world.metal','L+=pointResponse(v.p,N,V,diffuse,f0,r,a,z,scene,plane MASK_PASS PRIMARY_BEAM);',
        'L+=pointResponse(v.p,normalize(dot(plane,V)<0?-plane:plane),V,diffuse,f0,r,a,z,scene,plane MASK_PASS PRIMARY_BEAM);')]:
        p=d/file;p.write_text(replace(p.read_text(),old,new))

def adapter(lambert):
    s=ref.adapter()
    s=replace(s,'pref.refresh_devices()',"""pref.metalrt='ON'
    pref.refresh_devices()""")
    s=replace(s,'record(devices=devices)','record(devices=devices,rt=pref.metalrt)')
    s=replace(s,"l.location=source['position']","l.location=source['position'];l.data.shadow_soft_size=source['radius']")
    if lambert:
        s=replace(s,'    return mat',"""    lam=n.new('ShaderNodeBsdfDiffuse')
    lam.inputs['Roughness'].default_value=0
    link(tint.outputs[0],lam.inputs['Color'])
    link(lam.outputs[0],n['Material Output'].inputs[0])
    return mat""")
        s=replace(s,"    mesh.normals_split_custom_set_from_vertices(vv[:,3:6].tolist())","    mesh.polygons.foreach_set('use_smooth',np.zeros(len(mesh.polygons),bool))")
        s=replace(s,"c.pixel_filter_type='BOX'","c.pixel_filter_type='GAUSSIAN';c.filter_width=.01")
    s=replace(s,'for i in a.indices:',"""import os,resource
c.max_bounces=0
c.light_sampling_threshold=0
clip=json.loads(os.environ['CLIP'])
if clip:
    x,y=clip
    r.use_border=True
    r.border_min_x=(x-1.75)/3840
    r.border_max_x=(x+242.25)/3840
    r.border_min_y=1-(y+241.75)/2160
    r.border_max_y=1-(y-2.25)/2160
    r.use_crop_to_border=True
def render():
    if 'FINISHED' not in bpy.ops.render.render():raise RuntimeError('render')
for i in a.indices:
    t0=time.perf_counter()""")
    s=replace(s,'    record(frame=i,corner_error=err',"""    for l,z in zip(lights,sources(f)):
        if max(abs(l.data.shadow_soft_size-z['radius']), (l.location-Vector(z['position'])).length,
               (Vector(l.data.color)*l.data.energy/(4*math.pi)-Vector(z['power'])).length)>1e-4:
            raise RuntimeError('source mismatch')
    record(frame=i,corner_error=err""")
    s=replace(s,'        bpy.ops.render.render()',"""        t1=time.perf_counter()
        render()
        t2=time.perf_counter()
        record(wall=1000*(t2-t0),update=1000*(t1-t0),rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,stop=time.time())
        if os.environ['RATE']=='1':continue""")
    s=s[:s.index("        if tuple(im.size)")]+"""        w,h=im.size
        px=np.empty((h,w,4),np.float32)
        im.pixels.foreach_get(px.ravel())
        bpy.data.images.remove(im)
        path.unlink()
        rgb=np.ascontiguousarray(px[::-1,:,:3])
        if clip:
            if (w,h)!=(244,244):raise RuntimeError((w,h))
            # Blender truncates the normalized lower-left bounds at native size.
            u=x-int(np.float32(r.border_min_x)*3840)
            v=int(np.float32(r.border_max_y)*2160)-(2160-y)
            rgb=rgb[v:v+240,u:u+240].copy()
        if rgb.shape!=((240,240,3) if clip else (2160,3840,3)):raise RuntimeError(('extent',rgb.shape,w,h))
        if not np.isfinite(rgb).all():raise RuntimeError('radiance')
        read=time.perf_counter()
        z=(1.65*np.maximum(rgb,0))**1.24
        codes=np.rint(255*(z/(.74+z))**(1/2.2)).astype(np.uint8)
        record(read=1000*(read-t2),convert=1000*(time.perf_counter()-read))
        np.save(path.with_suffix('.npy'),rgb)
"""
    return s

def cycles(d,count,rate,clip=None,reference=False,diagnostic=None,poses=(0,1)):
    out=d/'cy'
    seeds=[7081,7082] if reference else [12003]
    cmd=[blender,'-b','--factory-startup','--debug-cycles','--python-exit-code','1','-P',d/'cycles.py','--',
         d/'sphere',out,'--samples',str(count),'--indices',*map(str,range(4) if rate else poses),
         '--seeds',*map(str,seeds)]
    if clip:cmd+=['--cpu']
    env=dict(os.environ,CLIP=json.dumps(clip),RATE=str(int(rate)))
    if diagnostic=='clean':cmd.remove('--debug-cycles')
    if diagnostic=='profile':env['CYCLES_METAL_PROFILING']='1'
    t=time.time()
    p=subprocess.run(cmd,env=env,
                     stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,errors='replace')
    s=p.stdout
    need(p.returncode==0,s[-2200:])
    e=list(map(json.loads,(out/'events.jsonl').read_text().splitlines()))
    need(e[0]['inputs']==run.inputs(d/'sphere'),'Blender packet mismatch')
    need(all(r.get('max_offset_error',0)<1e-5 for r in e),'object mismatch')
    if diagnostic=='clean':
        need(e[1]['rt']=='ON','MetalRT request lost')
    elif not clip:
        for mark in ('Using METAL layout.','Building mesh BLAS','Building TLAS','Path tracing on: Apple'):
            need(mark in s,'missing '+mark+' '+s[-1500:])
        need(e[1]['rt']=='ON' and len(e[1]['devices'])==1,'wrong GPU')
    else: need('Path tracing on:' in s and 'Using METAL layout.' not in s,'missing CPU')
    version=e[0]['version']+' '+e[0]['build']
    records=[r for r in e if 'wall' in r]
    if diagnostic:
        log(diagnostic,version,e[1],[round(r['wall'],4) for r in records],re.findall(r'CYCLES_FILTER .+',s))
        if diagnostic=='profile':
            log('render excluding sync',re.findall(r'Render time \(without synchronization\): ([.0-9e+-]+)',s))
            for m in re.finditer('dispatch stats:',s):print(s[m.start()-32:m.start()+3400])
            print('counter diagnostics',*[q for q in s.splitlines()
                 if any(t in q.lower() for t in ('dispatches','profiling','integrator_','gpu time','counter','kernel_intersect'))][-120:],sep='\n')
        shutil.rmtree(out)
        return
    if rate:
        trace=re.findall(r'Render time \(without synchronization\): ([.0-9e+-]+)',s)
        need(len(trace)==len(records)==4,'trace clock')
        mem=re.findall(r'\| Mem:[.\d]+M, Peak:([.\d]+)M',s)
        v=np.array([r['wall'] for r in records])
        result=(v,np.mean([r['update'] for r in records]),1000*np.mean(np.array(trace,float)),
                (records[0]['stop']-t)*1000,max(r['rss'] for r in records)/1e6,max(map(float,mem))*2**20/1e6,0.)
        bvh=[sum(map(float,re.findall(r'device_update \(build '+level+r' BVH[s]?\)\s+([.0-9e+-]+)s',s)))*250 for level in ('scene','object')]
        stage=re.findall(r'(?m)^\s*Path Tracing\s+([.0-9e+-]+)\s+',s)
        log('confirmed',version,e[1], 'Metal layout BLAS TLAS',len(trace),'traces, stage s',stage,'BVH scene/object ms',bvh)
    else:
        log('capture',version,('CPU' if clip else 'GPU'),count,seeds,'bridge and map ms',
            np.round(np.mean([[r['read'],r['convert']] for r in e if 'read' in r],axis=0),2))
        def image(i):
            a=[np.load(out/f'{i}-{seed}.npy') for seed in seeds]
            return np.stack([ref.display(sum(a)/len(a)),*map(ref.display,a)]) if reference else ref.display(a[0])
        result=np.stack([image(i) for i in poses])
    shutil.rmtree(out)
    return result

def godot(d,rate):
    out=d/'godot'
    os.environ.setdefault('GODOT',str(Path.home()/'Library/Caches/Aspect/Godot-4.7.2/Godot.app/Contents/MacOS/Godot'))
    args=[sys.executable,run.W/'third-party/run.py',d/'point','fast','rate' if rate else 'capture',out,'--poses','0,1,2,3']
    if not rate:args+=['--save','0,1']
    z=subprocess.run(args,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    need(z.returncode==0,z.stdout[-1500:])
    if rate:
        m=run.load(out/'receipt.json')
        need(m['inputs']==run.inputs(d/'point') and m['exit']==0,'Godot mismatch')
        a=run.read(out/'frames.csv')
        v=np.diff([float(a[0]['begin_us'])]+[float(q['done_us']) for q in a])/1000
        log('Godot',m['binary_sha256'],m['timing'])
        result=(v,m['timing']['update']['mean_ms'],0,m['launch_to_first_ms'],m['max_rss_bytes']/1e6,m['device_bytes']/1e6,m['pack_ms'])
    else:result=np.stack([run.rgb(out/f'{i:06}.png') for i in range(2)])
    shutil.rmtree(out)
    return result

def one(d,k,rate):
    if k=='Godot':return godot(d,rate)
    if k.startswith('C'):return cycles(d,int(k[1:]),rate)
    method,n=map(int,k.split('/'))
    run.MODES[k]=sf.options('P' if method else 'S',n)+(f' --emitter-method {method}' if method else '')
    if direct:run.MODES[k]+=' --no-reflect'
    out=d/'measure';c={}
    q=run.invoke(d/'engine/world',d/'sphere',k,4,0,out,() if rate else (0,1),counters=c)
    if rate:
        a=run.read(out/'frames.csv')
        v=np.diff([float(a[0]['begin_us'])]+[float(x['done_us']) for x in a])/1000
        result=(v,q['update'],q['gpu'],q['launch_first'],q['rss']/1e6,q['metal']/1e6,c.get('domain_compile_us',0)/1000)
    else:result=np.stack(list(q.values()))
    shutil.rmtree(out)
    return result

def clocks(d,modes,reps):
    rows={k:[] for k in modes}
    for i in range(reps):
        for k in (modes if i%2==0 else modes[::-1]):
            if i and k=='Godot':continue
            log('start',k,run.power().replace('\n',' '))
            a=one(d,k,True)
            rows[k].append(a)
            log('end',k,a[0],np.round(a[1:],3),run.power().splitlines()[0])
    for k,z in rows.items():
        v=np.stack([x[0] for x in z]);a=np.array([x[1:] for x in z])
        log('rate',k,*np.round([v.mean(),1000/v.mean(),v[:,1:].mean(),*np.percentile(v,[50,95,99]),*a.mean(0)[:3],*a.max(0)[3:5],a[:,5].mean(),*v.mean(1)],3))

def metrics(d,modes,name,plate,lambert):
    full=cycles(d,16,False,reference=True)
    x,y=box[name]
    crop=cycles(d,64,False,clip=(x,y),reference=True)
    limits=np.array([[15,20,65,85,22,28,255],[9,12,48,60,12,15,192],[7,10,40,50,8,10,128],[6.8,10,40,50,6,8,96]])
    def row(k,e,c):
        f=[*run.pair_rms(e),run.worst(run.tile(e))[0],run.worst(run.tile(e[1]-e[0]))[0],*run.pair_rms(c),abs(c).max()]
        log('score',k,*np.round(f,4),'pass',int(np.all(np.array(f)<=limits,axis=1).sum()),'worst(x,y)',run.worst(run.tile(e))[1:])
    row('split',(full[:,1].astype('f4')-full[:,2])/2,(crop[:,1].astype('f4')-crop[:,2])/2)
    log('registration central 3x3',np.round([run.rms(full[:,0,y+dy:y+dy+240,x+dx:x+dx+240].astype('f4')-crop[:,0]) for dy in (-1,0,1) for dx in (-1,0,1)],3))
    details={'CPU reference':crop[:,0]};before={}
    for k in modes:
        a=one(d,k,False);b=a[:,y:y+240,x:x+240]
        c=b.astype('f4')-crop[:,0]
        row(k,a.astype('f4')-full[:,0],c)
        log('crop SSIM loss',k,*np.round(sf.structural(b,crop[:,0]),6))
        details[k]=b.copy()
        if k.startswith('36/'):before[k[3:]]=a
        elif '/' in k and not k.startswith('0/') and k.split('/')[1] in before:
            delta=a.astype('i2')-before[k.split('/')[1]]
            prior=before[k.split('/')[1]]
            j=tuple(map(int,np.unravel_index(abs(delta).argmax(),delta.shape)[:3]))
            log('largest code shift at pose,y,x / prior,current,reference,halves',j,prior[j],a[j],full[j[0],:,j[1],j[2]])
            log('delta vs 36',k,*np.round(run.pair_rms(delta),5),abs(delta).max(),int((abs(delta)>32).any(-1).sum()))
        log('peak crop pose,y,x,channel,got,reference,halves',k,end_marker(c,b,crop))
    if lambert:spots(d,details,x,y)
    if plate and not lambert:
        comparison_strip(name,full[:,0],details,plate)
    elif plate:
        p=Image.new('RGB',(len(details)*242,516),'#102532');pen=ImageDraw.Draw(p)
        for i,(k,a) in enumerate(details.items()):
            pen.text((242*i+6,6),k,fill='white')
            for j in range(2):p.paste(Image.fromarray(a[j]),(242*i,30+j*242))
        p.save(plate)
def comparison_strip(name,full,details,plate):
    # Native crops retain the pixel coordinates used by the test.
    methods=[k for k in ('Godot','C8','0/64','36/64','46/64','CPU reference') if k in details]
    title=dict(first='Grey & White  /  Wig42',town='Truck Town  /  Godot contributors',
               sponza='Sponza  /  Crytek, A. Pestana',second='Country Kitchen  /  Jay-Artist')[name]
    w=376+252*len(methods)
    p=Image.new('RGB',(w,324),'#111b27')
    pen=ImageDraw.Draw(p)
    font=lambda n:ImageFont.truetype('/System/Library/Fonts/Helvetica.ttc',n)
    def label(x,y,text,size=17,color='#e6f0f7'):pen.text((x,y),text,font=font(size),fill=color)
    label(14,12,title,19)
    x,y=box[name]
    thumb=Image.fromarray(full[0]).resize((352,198),Image.Resampling.LANCZOS)
    p.paste(thumb,(14,48))
    pen.rectangle((13+x*352/3840,47+y*352/3840,15+(x+240)*352/3840,49+(y+240)*352/3840),outline='#52edda',width=2)
    label(14,260,'Cycles 32 paths   /   frame 0',16)
    label(14,284,f'Native 240 px crop at ({x}, {y})',15,'#a4bcce')
    names={'Godot':'Godot   /   point','C8':'Cycles   /   8 paths',
           '0/64':'World rays   /   64','36/64':'World M36   /   64',
           '46/64':'World M46   /   64','CPU reference':'Cycles CPU   /   128'}
    for i,k in enumerate(methods):
        u=376+i*252
        label(u,14,names[k],18)
        p.paste(Image.fromarray(details[k][0]),(u,46))
        if k!='CPU reference':
            score=run.pair_rms(details[k].astype('i2')-details['CPU reference'])
            label(u,294,'Pair RMS %.2f    Change %.2f'%tuple(score),14)
        else:label(u,294,'Split reference',14)
    p.save(plate)

def spots(d,details,x,y):
    # Diagnostic, separate from the frozen gates. Select a common grid plus
    # each method's worst discrepancy against the independent CPU crop.
    target=details['CPU reference']
    grid=[(j,x+u,y+v) for j in (0,1) for u in range(30,240,60) for v in range(30,240,60)]
    qs=list(grid)
    for k,a in details.items():
        if k=='CPU reference':continue
        delta=abs(a.astype('i2')-target)
        j,v,u,_=map(int,np.unravel_index(delta.argmax(),delta.shape))
        if (j,x+u,y+v) not in qs:qs.append((j,x+u,y+v))
    z=subprocess.check_output([blender,'-b','--factory-startup','--python-exit-code','1','-P',
          Path(__file__).with_name('external_lambert.py'),'--',d/'sphere',json.dumps(qs)],text=True)
    order=sorted(qs)
    samples=list(map(json.loads,re.findall(r'^spot (.+)$',z,re.M)))
    need(sorted(tuple(q[:3]) for q in samples)==order,'missing independent checks')
    a,b,c=np.array([q[3] for q in sorted(samples)]).transpose(1,0,2)
    pred=ref.display((a+b)/2)
    mask=np.array([q in grid for q in order])
    log('spot split/offset RMS',run.rms((ref.display(a).astype('f4')-ref.display(b))*.5),
        run.rms(ref.display(a).astype('f4')-ref.display(c)))
    for k,q in details.items():
        measured=np.array([q[t,v-y,u-x] for t,u,v in order])
        e=measured.astype('f4')-pred
        log('spot',k,'grid RMS, selected peaks RMS, max, predicted/actual at selected peaks',
            np.round([run.rms(e[mask]),run.rms(e[~mask]),abs(e).max()],3),pred[~mask].tolist(),measured[~mask].tolist())
    log('peak sites',np.array(order)[~mask].tolist())
def end_marker(c,b,crop):
    j=np.unravel_index(abs(c).argmax(),c.shape)
    return list(map(int,j))+[b[j].tolist(),crop[j[0],:,j[1],j[2]].tolist()]

def revisit(d):
    """Additional public scene diagnostics, separate from external rate clocks."""
    import persistent
    e=d/'engine/world'
    # Observe cell state without adding a lookup probe or writing to it.
    anchor='            beams.domain.buildCells(cb,a,z,beams.atlas);'
    persistent.edit(e.parent,'world.mm',anchor,
                    '            boundary(cb,2,begin);printf("raster %.6f\\n",stageGPU[2]);\n'+anchor)
    anchor='        engine.beams.collect();'
    persistent.edit(e.parent,'world.mm',anchor,anchor+persistent.CELLS)
    persistent.host(e)
    if direct:
        options=persistent.contour_law.options
        persistent.contour_law.options=lambda m,n:options(m,n)+' --no-reflect'
    seq=run.load(d/'sphere/frames.json')
    f=e.parent/'persistent.metal'
    s=f.read_text()
    for tag in ('reuse','fresh'):
        if tag=='fresh':
            # Disable both same-cell and neighbor retrieval, retaining bounds.
            f.write_text(replace(replace(s,'if(containsLaw(old','if(false&&containsLaw(old'),
                                 'found==tiles&&j<5','false&&found==tiles&&j<5'))
        for indirect in ((False,) if direct else (False,True)):
            name=tag+str(int(indirect))
            receipt=persistent.execute(d,e,46,16,name,seq,indirect,True)
            need(('reflection='+str(int(not direct))+' gather=0') in receipt,'stage routing')
            persistent.execute(d,e,46,16,name+'rgb',seq,indirect,False,range(4))
    for k in (('0',) if direct else ('0','1')):
        for i in range(4):
            a,b=[run.rgb(d/(t+k+'rgb')/f'{i:06}.png') for t in ('reuse','fresh')]
            delta=a.astype('i2')-b
            site=np.unravel_index(abs(delta).argmax(),delta.shape)[:2]
            log('rebuild delta',k,i,run.rms(delta),abs(delta).max(),np.any(delta,axis=2).sum(),
                tuple(map(int,site)),a[site].tolist(),b[site].tolist())

def grid(d):
    z=subprocess.check_output([blender,'-b','--factory-startup','--python-exit-code','1','-P',
         Path(__file__).with_name('external_lambert.py'),'--','--grid',d/'sphere','[]'],text=True)
    rows=list(map(json.loads,re.findall(r'^grid (.+)$',z,re.M)))
    need([r[:3] for r in rows]==[[i,x,y] for i in (2,3) for y in range(60,2160,120) for x in range(60,3840,120)],'grid order')
    mask=np.array([r[3] for r in rows]).reshape(2,-1)
    a,b=np.array([r[4] for r in rows]).transpose(1,0,2).reshape(2,2,-1,3)
    target=ref.display((a+b)/2)
    def show(k,e):
        log(k,'spatial, motion, peak, mixed RMS, peak',*np.round([*run.pair_rms(e),abs(e).max(),run.rms(e[mask]),abs(e[mask]).max()],4))
    log('grid partial',mask.sum(axis=1))
    show('split',(ref.display(a).astype('f4')-ref.display(b))*.5)
    for k in ('C8','0/16','36/16','46/16'):
        if k=='C8':arr=cycles(d,8,False,poses=(2,3))
        else:
            m=int(k.split('/')[0])
            run.MODES[k]=sf.options('P' if m else 'S',16)+(f' --emitter-method {m}' if m else '')
            f=run.invoke(d/'engine/world',d/'sphere',k,4,0,d/('grid'+str(m)),(2,3))
            arr=np.stack([f[i] for i in (2,3)])
        show(k,arr[:,60::120,60::120].reshape(2,-1,3).astype('f4')-target)
def current(d,a):
    # Follow-up on a live checkout. Preserve all clock rows and compare
    # the same first pair against the reference-scored frozen outputs.
    import persistent
    need(not (a.frozen or a.lambert or a.historical_return),'current direct profile only')
    clocks(d,a.modes,a.runs)
    v={k:one(d,k,False) for k in a.modes if k.split('/')[0] in ('0','36','46')}
    persistent.restore(d/'engine')
    x,y=box[a.scene]
    for k,q in v.items():
        delta=q.astype('i2')-one(d,k,False)
        crop=delta[:,y:y+240,x:x+240]
        site=tuple(map(int,np.unravel_index(abs(delta).argmax(),delta.shape)[:3]))
        log('live minus frozen',k,'changed pixels',int(np.any(delta,axis=-1).sum()),
            'full, change, worst tiles, crop, crop change, crop peak, peak',
            *np.round([*run.pair_rms(delta),run.tile(delta).max(),run.tile(delta[1]-delta[0]).max(),
                       *run.pair_rms(crop),abs(crop).max(),abs(delta).max()],6),'at pose y x',site)
def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scene',choices=box)
    p.add_argument('--frozen',action='store_true',help='restore measured pre-guard route in scratch')
    q=p.add_mutually_exclusive_group()
    q.add_argument('--direct',action='store_true',help='disable metallic return in score and clock runs (default)')
    q.add_argument('--historical-return',action='store_true',help='replay older --bypass with metal returns eligible')
    p.add_argument('--lambert',action='store_true')
    p.add_argument('--sponza-packet',type=Path)
    p.add_argument('--engine',type=Path,help='optional unmodified build from benchmark/run.build')
    p.add_argument('--modes',nargs='+',default=None)
    p.add_argument('--runs',type=int,default=2)
    p.add_argument('--action',choices=('all','clock','quality','prepare','revisit','diagnose','footprint','glossy','contrast','grid','current'),default='all')
    p.add_argument('--plate',type=Path)
    a=p.parse_args()
    if a.modes is None:
        a.modes='Godot C2 C8 0/16 36/16 46/16 0/64 36/64 46/64'.split()
        if a.lambert:a.modes.insert(3,'C32')
        if a.action=='current':a.modes='0/16 36/16 44/16 45/16 46/16 0/64 36/64 46/64'.split()
    need(run.sha(Path(__file__).with_name('EXTERNAL_PROTOCOL.md'))==protocol,'changed criteria')
    packet(d,a.scene,a.lambert,a.sponza_packet)
    s=run.load(d/'sphere/scene.json')
    need(all(not m.get('transmission',0) and m['cutoff']<0 and not m.get('normal') for m in s['materials']),'review eligibility')
    log('eligible metallic materials / triangles',sum(m['metallic']>0 for m in s['materials']),
        sum(b['count']//3 for b in s['draws'] if s['materials'][b['material']]['metallic']>0))
    check=run.verify_profile
    def verify(flags,log,packet=None):
        check(flags,log,packet)
        expected=int('--no-reflect' not in flags)
        need(re.findall(r'^reflection=(\d) gather=0 normals=1 glass=1$',log,re.M)==[str(expected)],'reflection routing')
        need('indirect=disabled' in log,'diffuse return')
        if a.action=='current' and '--emitter-method' in flags and int(flags[flags.index('--emitter-method')+1])>=44:
            live='primary_laws_only=' in (d/'engine/world.mm').read_text()
            need(('primary_laws_only=1' in log)==live,'automatic bank routing')
    run.verify_profile=verify
    global direct
    direct=not a.historical_return
    if a.engine:
        shutil.copytree(a.engine,d/'engine')
    else:run.build(d/'engine')
    if a.frozen:
        import persistent
        persistent.restore(d/'engine')
    if a.lambert:patch(d/'engine')
    py=d/'cycles.py';py.write_text(adapter(a.lambert));compile(py.read_text(),str(py),'exec')
    log('engine',comparison.fingerprint(run.files(d/'engine')),'adapter',run.sha(py)[:16])
    if a.action=='current':current(d,a)
    if a.action=='revisit':
        revisit(d)
    if a.action=='grid':
        need(a.lambert,'grid requires common Lambert inputs')
        grid(d)
    if a.action=='contrast':
        direct=False
        old=one(d,'46/16',False)
        direct=True
        new=one(d,'46/16',False)
        delta=new.astype('i2')-old
        j=tuple(map(int,np.unravel_index(abs(delta).argmax(),delta.shape)[:3]))
        log('return disabled spatial/motion delta, changed pixels, peak at',run.pair_rms(delta),
            np.any(delta,axis=-1).sum(),abs(delta).max(),j,old[j],new[j])
    if a.action=='glossy':
        need(a.scene=='first' and not a.lambert,'postselected Grey material inspection')
        world=one(d,'0/64',False)[:,480:600,1200:1320]
        base=py.read_text()
        for mis in (True,False):
            py.write_text(replace(base,'c.max_bounces=0',f'c.max_bounces=0\nfor lamp in lights:lamp.data.cycles.use_multiple_importance_sampling={mis}'))
            crop=cycles(d,32,False,clip=(1200,480),reference=True)[:,:,:120,:120]
            delta=world.astype('i2')-crop[:,0]
            j=tuple(map(int,np.unravel_index(abs(delta).argmax(),delta.shape)[:3]))
            log('postselected',mis,'world/CPU mean RGB',world.mean((0,1,2)),crop[:,0].mean((0,1,2)),
                'RMS, split',run.rms(delta),run.rms((crop[:,1].astype('i2')-crop[:,2])*.5),
                'max at',j,world[j],crop[:,0][j])
    if a.action=='footprint':
        need(a.scene=='first' and a.lambert,'postselected Grey diffuse inspection')
        sites=[[1,1870,1089],[0,1958,1085],[0,1959,1085],[0,3547,319],[0,3551,316]]
        z=subprocess.check_output([blender,'-b','--factory-startup','--python-exit-code','1','-P',
            Path(__file__).with_name('external_lambert.py'),'--','--footprint',d/'sphere',json.dumps(sites)],text=True)
        for q in z.splitlines():
            if q.startswith(('spot ','foot ')):
                key=q.split()[0]
                v=json.loads(q[5:])
                log(key,v[:-1],ref.display(np.array(v[-1])).tolist())
    if a.action=='diagnose':
        py.write_text(replace(py.read_text(),'def render():','def render():\n    print("CYCLES_FILTER",c.pixel_filter_type,c.filter_width,c.samples)'))
        for diag in ('clean','profile'):cycles(d,8,True,diagnostic=diag)
    if a.action in ('all','clock'):clocks(d,a.modes,a.runs)
    if a.action in ('all','quality'):metrics(d,a.modes,a.scene,a.plate,a.lambert)

if __name__=='__main__':sys.exit(scratch.managed(main))
