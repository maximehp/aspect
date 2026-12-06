"""Native compatibility check. See SURVIVING.md for gates, scope and asset provenance."""
import sys
sys.dont_write_bytecode=True
import argparse,os,shutil,subprocess,tempfile,time
from pathlib import Path
import surviving as s
from surviving import M,p,run,np,need,log,scratch
import hard,finite

def compose(d,packet):
    # The opaque source compiler must reject the original cutout flowers.
    # Retain only the authored transmitting solid. No mesh scaling, retessellation
    # or optical changes. The compatibility placement is explicitly a composite.
    v=packet or hard.glass(d)
    q=run.load(v/'scene.json')
    b=[b for b in q['draws'] if q['materials'][b['material']]['transmission']>0]
    need(len(b)==1 and sum(x['count'] for x in q['draws'] if q['materials'][x['material']]['cutoff']>=0)==11454,'unexpected Vase')
    b=b[0];mat=q['materials'][b['material']]
    need(b['count']==9600 and mat['transmission']==1 and mat['ior']==1.5,'authored glass')
    scene=d/'sphere'
    t=run.load(scene/'scene.json');fs=run.load(d/'track.json')[:2]
    need(all(m.get('transmission',0)==0 and m['cutoff']<0 for m in t['materials']),'opaque receiver packet required')
    verts=np.fromfile(v/'vertices.bin','<f4').reshape(-1,8)
    idx=np.fromfile(v/'indices.bin','<u4')[b['first']:b['first']+b['count']]
    ids,inv=np.unique(idx,return_inverse=True)
    verts=verts[ids]
    f=fs[0]
    centre=np.array(f['eye'])+.72*(np.array(f['forward'])+(600/1920-1)*np.array(f['right'])+(1-600/1080)*np.array(f['up']))
    verts[:,:3]+=centre-.5*(verts[:,:3].min(0)+verts[:,:3].max(0))
    off=len(f['offsets'])
    for f in fs:f['offsets'].append([0]*3)
    J=scene/'indices.bin';V=scene/'vertices.bin'
    t['draws'].append(dict(name='GlassTransmission',first=J.stat().st_size//4,count=len(idx),object=off,material=len(t['materials'])))
    t['materials'].append(mat)
    with J.open('ab') as fp:(inv+V.stat().st_size//32).astype('<u4').tofile(fp)
    with V.open('ab') as fp:verts.tofile(fp)
    run.put(scene/'scene.json',t);run.put(scene/'frames.json',fs);run.put(d/'track.json',fs)
    start=time.perf_counter()
    low=verts[:,:3].min(0);high=verts[:,:3].max(0)
    need(all(f['offsets'][off]==[0]*3 for f in fs),'rebind bound after glass motion')
    log('glass',low,high,'bounds_us',(time.perf_counter()-start)*1e6)
    # Ensure arbitrary adaptation does not embed the vase in another mesh.
    v=np.fromfile(V,'<f4').reshape(-1,8);ix=np.fromfile(J,'<u4')
    for f in fs:
        for b in t['draws'][:-1]:
            x=v[ix[b['first']:b['first']+b['count']],:3].reshape(-1,3,3)+f['offsets'][b['object']]
            need(np.all(np.any((x.min(1)>high)|(x.max(1)<low),axis=1)),f"object may intersect {b['name']}")
    return low,high

def adapt(e,bounds):
    # All convex combinations of a displaced launch and any spherical
    # endpoint remain disjoint from the glass when separated on one axis.
    # Guard both actual and undisplaced launch. This prepass admits no
    # caustic or heterogeneous shadow contract.
    vec=lambda v:'float3('+','.join(f'{float(x):.10e}f' for x in v)+')'
    low,high=map(vec,bounds)
    M.edit(e,'beams.metal','    uint domainId;','    uint domainId; bool exitOpaque;')
    mark='            L+=beta*secondaryRadiance(h,w,a,z,field,scene MASK_PASS SEG_PASS);'
    M.edit(e,'world.metal',mark,'''            beams.exitOpaque=step>0&&!inside&&!tir&&h.hit&&h.transmission<=0&&any(beta>0);
            // Exit audit.
'''+mark+'''
            beams.exitOpaque=false;''')
    # shape==0 only, leave even previously resolved cheap cases untouched
    mark='    if(!shape&&!a.inside&&(g.primaryClear||AP_SECONDARY)&&'
    M.edit(e,'domain.metal',mark,'''    bool afterExit=g.exitOpaque&&!g.primaryClear;
    bool dry=false;
    if(afterExit){
        float3 C=a.origin+a.d-.0003f*a.N;
        dry=any(max(a.origin,C+radius)+.002f<'''+low+''')||
            any(min(a.origin,C-radius)-.002f>'''+high+''');
        // Bundle audit.
    }
    if(!shape&&!a.inside&&dry&&''')
    M.edit(e,'domain.metal','&4095u)==0','&63u)==0')

def instrument(e):
    s_instrument(e)
    # Borrow the unused tail of the diagnostic allocation as a packed
    # delivery mask. The reader rejects any overlap with sampled launches.
    M.edit(e,'beams.metal','bool exitOpaque;','bool exitOpaque; uint exitPixel;')
    M.edit(e,'world.metal','    beams.history=history;', '    beams.exitPixel=uint(h.clip.x)+3840*uint(h.clip.y);beams.history=history;')
    M.edit(e,'domain.metal','            uint counts[15]=',
           '            atomic_fetch_or_explicit(g.apCounts+16+15*16384+12000*72+g.exitPixel/32,1u<<(g.exitPixel%32),memory_order_relaxed);uint counts[15]=')
    M.edit(e,'domain.metal','if(index<16384){','if(index<12000){')
    inc=lambda name,i:f'atomic_fetch_add_explicit({name}.apCounts+{i},1u,memory_order_relaxed);'
    M.edit(e,'world.metal','// Exit audit.','if(!tir)'+inc('beams',6)+'else '+inc('beams',7)+
        'if(beams.exitOpaque){'+inc('beams',8)+'if(step>=3)'+inc('beams',9)+'}')
    M.edit(e,'domain.metal','// Bundle audit.','if(g.apCounts){'+inc('g',10)+'if(dry)'+inc('g',11)+'else '+inc('g',12)+'}')
s_instrument=s.instrument

capture_audit=False
def launch(d,e,k,out,n,extra=()):
    if out.startswith('count') and capture_audit:extra=['--save-frame','0','--save-frame','1']
    raw=subprocess.check_output([e/'world','--scene',d/'sphere/scene.json','--frames',d/'track.json',
       '--count',str(n),'--out',d/out,*run.MODES[k].split(),*extra],text=True)
    run.verify_profile(run.MODES[k].split(),raw,run.load(d/'sphere/scene.json'))
    need(all(x in raw for x in ('native=3840x2160','glass_interfaces=8','glass=1','indirect=disabled')),'unexpected optics')
    if out.startswith('count'):
        buf=np.fromfile(d/'sample.bin','u4').reshape(n,-1)
        need(max(buf[:,0])<=12000,'diagnostic mask overlap')
        rawmask=buf[:,16+15*16384+12000*72:][:,:3840*2160//32]
        mask=np.unpackbits(rawmask.view('u1'),axis=1,bitorder='little').reshape(n,2160,3840)
        np.save(d/f'mask-{k}',mask)
        log(k,'actual delivered routes',mask.sum((1,2)),mask[:,480:720,480:720].sum((1,2)))
        log(k,'transmissions,TIR,opaque exits,step>=3,post-shortcut exit bundles,dry,other',buf[:,6:13])
    return raw

def physical(d):
    ref=finite.common.ref
    src=ref.adapter().replace("l.location=source['position']","l.location=source['position'];l.data.shadow_soft_size=source['radius']")
    extra='''c.max_bounces=c.transmission_bounces=8
c.diffuse_bounces=0
c.glossy_bounces=1
r.use_border=True
r.use_crop_to_border=False
r.border_min_x=478/3840
r.border_max_x=722/3840
r.border_min_y=1-722/2160
r.border_max_y=1-478/2160
'''
    src=src.replace('for i in a.indices:\n',extra+'for i in a.indices:\n')
    need('l.data.shadow_soft_size=source' in src and extra in src,'reference changed')
    path=d/'ref.py';path.write_text(src)
    cmd=[os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),'-b','--factory-startup',
         '--python-exit-code','1','-P',path,'--',d/'sphere',d/'raw','--indices','0','1','--cpu',
         '--samples','64','--seeds','2031','2032']
    with tempfile.TemporaryFile('w+t') as f:
        if subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT).returncode:
            f.seek(0);raise RuntimeError(f.read()[-3000:])
    def read(i):
        a,b=[np.load(d/f'raw/{i}-{j}.npy',mmap_mode='r')[480:720,480:720] for j in (2031,2032)]
        return np.stack([ref.display(z) for z in ((a+b)*.5,a,b)])
    return np.stack([read(i) for i in range(2)]).astype(float)

def witness(d,i,x,y):
    # Independent double precision nearest intersections at one retrospectively
    # selected changed pixel. No claim that raster interpolation gives the
    # identical float path, nor that one witness proves every path.
    root=d/'sphere';f=run.load(root/'frames.json')[i]
    draws=run.load(root/'scene.json')['draws']
    glass=draws[-1]['first']//3
    v=np.fromfile(root/'vertices.bin','<f4').reshape(-1,8).astype(float)
    ix=np.fromfile(root/'indices.bin','<u4').reshape(-1,3)
    shift=np.empty((len(ix),3))
    for b in draws:
        shift[b['first']//3:(b['first']+b['count'])//3]=f['offsets'][b['object']]
    unit=lambda x:x/np.linalg.norm(x)
    o=np.array(f['eye']);inside=False
    w=unit(np.array(f['forward'])+np.array(f['right'])*((x+.5)/1920-1)+np.array(f['up'])*(1-(y+.5)/1080))
    for step in range(9):
        best=None
        for j in range(0,len(ix),8192):
            q=ix[j:j+8192]
            a,b,c=v[q,:3].transpose(1,0,2);e=b-a;g=c-a;p=o-shift[j:j+len(q)]-a
            h=np.cross(w,g);z=np.cross(p,e)
            dot=lambda a,b:(a*b).sum(-1)
            det=dot(e,h)
            with np.errstate(divide='ignore',invalid='ignore'):
                t=dot(g,z)/det;u=dot(p,h)/det;l=dot(w,z)/det
                m=np.where((t>=.0002)&(u>=0)&(l>=0)&(u+l<=1),t,np.inf)
            k=m.argmin()
            if np.isfinite(m[k]) and (best is None or m[k]<best[0]):
                best=m[k],j+k,np.array([1-u[k]-l[k],u[k],l[k]]),unit(np.cross(e[k],g[k]))
        if best is None:return log('independent miss')
        t,k,b,wall=best;o=o+t*w
        log('independent',step,k,round(t,8),o.round(6),'glass' if k>=glass else 'opaque')
        if k<glass:return
        n=unit(b@v[ix[k],3:6])
        if n@w>0:n=-n
        if (wall@w>0)!=inside:return log('side mismatch')
        if inside:wall=-wall
        for g in (n,wall):
            eta=1.5 if inside else 1/1.5
            c=-g@w;r=1-eta**2*(1-c*c)
            mirror=w+2*c*g
            bend=eta*w+(eta*c-np.sqrt(max(0,r)))*g
            if g@wall>0 and mirror@wall>=0 and (r<0 or bend@wall<=0):break
        if r>=0:inside=not inside
        w=unit(bend if r>=0 else mirror)

def images(d,keys,plate):
    # Physical and camera-motion comparisons use the frozen Kitchen crop.
    def error(x):
        rms=lambda v:round(float(np.sqrt(np.einsum('i,i->',v.ravel(),v.ravel(),dtype='f8')/v.size)),5)
        return rms(x),rms(x[1]-x[0]),int(abs(x).max())
    shots={}
    for j,k in enumerate(keys+[keys[-1]]):
        q=run.invoke(s.path_for(d,k)/'world',d/'sphere',k,2,0,d/f'shot{j}',[0,1],frames=d/'track.json')
        x=np.stack([q[i] for i in range(2)]).astype('i2')
        if k not in shots and (d/('count'+k)).exists():
            check=np.stack([run.rgb(d/('count'+k)/f'{i:06d}.png') for i in range(2)])
            err=check-x
            log('audit vs delivered',k,np.any(err!=0,axis=3).sum((1,2)),abs(err).max((1,2,3)))
        if j:
            u=x-prior
            i,y,z,_=np.unravel_index(abs(u).argmax(),u.shape)
            log('delivered',k,'vs',keys[j-1],
                np.any(u!=0,axis=3).sum((1,2)),error(u),(int(i),int(z),int(y)))
            if j==2:
                log('delivered y vs H',np.any(x!=base,axis=3).sum((1,2)),error(x-base))
                if (d/'mask-y64.npy').exists():
                    mask=np.load(d/'mask-y64.npy').astype(bool)
                    i,y,z,_=np.unravel_index((mask[...,None]*abs(u)).argmax(),u.shape)
                    log('largest routed change',int(i),int(z),int(y),u[i,y,z])
                    witness(d,i,z,y)
                    log('route mismatch',np.count_nonzero(mask!=np.load(d/'mask-z64.npy')))
                    log('changes outside operation',np.any(u[~mask]!=0,axis=1).sum(),abs(u[~mask]).max())
                outside=u.copy();outside[:,480:720,480:720]=0
                log('changed outside crop',np.any(outside!=0,axis=3).sum((1,2)))
        else:base=x
        prior=x
        if k not in shots:shots[k]=x[:,480:720,480:720].astype(float)
    ref=physical(d)
    if plate:
        from PIL import Image,ImageDraw
        frames=[]
        for i in range(2):
            v=Image.new('RGB',(960,267),(19,24,33))
            pen=ImageDraw.Draw(v)
            for j,(name,x) in enumerate(zip(('World H64','Shifted control z64','Surviving support y64','Cycles 128 spp'),
                                             (*shots.values(),ref[:,0]))):
                v.paste(Image.fromarray(x[i].astype('u1')),(j*240,27))
                pen.text((j*240+9,7),name,fill='white')
            frames.append(v)
        frames[0].save(plate,save_all=True,append_images=frames[1:],duration=800,loop=0,optimize=True)
    log('physical split proxy',error((ref[:,1]-ref[:,2])/2))
    for k,x in shots.items():log('physical',k,error(x-ref[:,0]))
    if (d/'mask-y64.npy').exists():
        mask=np.load(d/'mask-y64.npy')[:,480:720,480:720].astype(bool)
        def routed(x):
            rms=lambda z:round(float(np.sqrt(np.mean(z*z))),6)
            return rms(x[mask]),rms((x[1]-x[0])[mask[0]&mask[1]])
        log('routed split proxy',routed((ref[:,1]-ref[:,2])/2))
        for k,x in shots.items():log('routed',k,routed(x-ref[:,0]))

def main(d):
    t=argparse.ArgumentParser(description=__doc__)
    t.add_argument('--vase',type=Path,help='existing hard.glass packet cache, otherwise fetch public upstream')
    t.add_argument('--plate',type=Path)
    t.add_argument('--smoke',action='store_true')
    t.add_argument('--clock',action='store_true')
    t.add_argument('--audit',action='store_true')
    t.add_argument('--images',action='store_true')
    t.add_argument('--orders',type=int,choices=(1,2),default=2)
    a=t.parse_args();need(a.smoke or a.clock or a.audit or a.images,'choose a check')
    a.scene='second';a.secondary=True;a.bands=4;a.table=None;a.frames=2
    log('start',p.p.power())
    p.prepare(d,a,['H64'])
    bounds=compose(d,a.vase)
    keys=['H64','z64','y64']
    flags=run.MODES['H64'].replace('--no-glass','--glass-interfaces 8')
    for k in keys:
        e=s.path_for(d,k)
        shutil.copytree(p.exe(d,'H64').parent,e)
        run.MODES[k]=flags
        if k!='H64':
            s.patch(e,k,a)
            adapt(e,bounds)
    p.exe=lambda d,k:s.path_for(d,k)/'world'
    s.instrument=instrument;s.launch=launch
    if a.smoke:
        log(launch(d,s.path_for(d,'y64'),'y64','smoke',1)[-800:])
    if a.clock:
        rows={k:{} for k in keys};p.timing(d,a,keys,(0,1),rows,{})
        log('clocks',rows)
    if a.audit:
        global capture_audit
        capture_audit=a.images
        for k in keys[1:]:s.audit(d,k,2,not a.images)
    if a.images:images(d,keys,a.plate)
    log('end',p.p.power())
if __name__=='__main__':sys.exit(scratch.managed(main))
