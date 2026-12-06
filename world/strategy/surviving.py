"""Native finite-source aperture reduction. Builds and frame data are disposable."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import argparse,os,re,shutil,subprocess
import progress as p,progress_audit as pa
from progress import M,run,np,need,log,scratch
here=Path(__file__).parent
# Plain, point test, continuous, signed moment, exploratory probe, packed.
modes={'r':(0,0,0),'t':(1,0,0),'a':(2,0,0),'c':(2,1,0),'e':(2,0,1),'b':(3,0,0),'f':(3,0,0),'l':(2,0,0),'i':(2,0,0),'j':(2,0,0),'k':(3,0,0),**dict.fromkeys('udvn',(2,0,0)),**dict.fromkeys('gyxzh',(3,0,0))}
def path_for(d,k):return d/(("control-" if k[0].isupper() else "")+k)
def source(name):return (here/('surviving'+name+'.metal')).read_text()
def patch(e,k,a):
    kind,cv,seek=modes[k[0]];n=int(k[1:])
    need(4<=n<=256 and n%a.bands==0 and 1024%a.bands==0,'samples must divide into bands')
    ring={"i":1,"j":2,"k":2}.get(k[0],0)
    pair=k[0] in "udvn"
    four=k[0] in "gyxzh"
    need(not four or a.bands==4,"four-way specialization")
    flags=dict(RING=ring,KIND=kind,CV=cv,SEEK=seek,CHEAP=int(k[0] in "fl"),SAMPLES=n,BANDS=a.bands,SECONDARY=int(a.secondary),AUDIT=0)
    code=''.join(f'#define AP_{key} {v}\n' for key,v in flags.items())
    code+=f'#define PAIR_BAND {int(k[0]=="v")}\n#define PAIR_TRIG {int(k[0]=="d")}\n#define PAIR_DISCOVER {int(k[0]!="n")}\n'
    code+=(here/'survivor_face.metal').read_text()+source('')
    if four:code+=f'#define FOUR_BAND {int(k[0] in "yz")}\n#define FOUR_PROBES {6 if k[0]=="x" else 0 if k[0]=="z" else 2}\n'+source('_four')
    if ring:code+=source('_ring')
    if pair:code+=source('_pair')
    if k[0]=='h':
        # Diagnose whether arbitrary witness choice drives replay drift.
        # Change only the two exploratory queries. Residual rays keep
        # exactly the same ordinary binary traversal.
        code=code.replace('thread bool &visible,','thread bool &visible,bool closest,')
        code=code.replace('pick.accept_any_intersection(true);','pick.accept_any_intersection(!closest);')
        code=code.replace(',phi,w,visible,log);',',phi,w,visible,false,log);')
        code=code.replace('*.25f:x[b],phi,w,visible,false,log);','*.25f:x[b],phi,w,visible,true,log);')
        need(code.count(',visible,true,log);')==1,'one discovery call')
    anchor='inline float3 domainResponse('
    M.edit(e,'domain.metal',anchor,code+'\n'+anchor)
    anchor='    if(g.primaryClear&&!shape&&!a.inside){'
    M.edit(e,'domain.metal',anchor,source('_hook').replace('apertureResidual(','ringResidual(' if ring else 'pairResidual(' if pair else 'fourResidual(' if four else 'apertureResidual(')+'\n'+anchor)
def instrument(e):
    edit=lambda f,x,y:M.edit(e,f,x,y)
    def after(f,x,y):edit(f,x,x+y)
    edit('domain.metal','#define AP_AUDIT 0','#define AP_AUDIT 1')
    edit('domain.metal','// Aperture reference helpers',source('_check'))
    after('beams.metal','struct BeamReader {',' device atomic_uint *apCounts;')
    edit('beams.metal','BeamReader g={atlas,','BeamReader g={nullptr,atlas,')
    after('world.metal','fragment float4 shade(GradIn h [[stage_in]],',' device atomic_uint *apCounts [[buffer(28)]],')
    edit('world.metal','BeamReader beams={atlas,','BeamReader beams={apCounts,atlas,')
    after('world.metal','struct Landing {','uint apID;')
    after('world.metal','        s.hit=true;s.p=origin+w*h.distance;s.n=normalize(s.n);','s.apID=j/3+1;')
    # Replay ordered rays using the weaker opaque any-hit contract.
    for mark,o,l in [('    t=land(scene,p+.0003f*g,w,beams.v,beams.ix,beams.starts,beams.b,a);','p+.0003f*g','t'),
                     ('        Landing s=land(scene,p+N*.0003f,w,vertices,indices,starts,batches,a);','p+N*.0003f','s')]:
        after('world.metal',mark,'''
#if SOURCE_METHOD==36 && defined(ARC_CLEAR)
        if(beams.apCounts!=nullptr&&(sourceHash(as_type<uint>(p.x)^sourceHash(as_type<uint>(p.y)))&255u)==0){
            intersector<triangle_data,instancing> first;
            first.assume_geometry_type(geometry_type::triangle);
            first.force_opacity(forced_opacity::opaque);first.accept_any_intersection(true);
            float3 apO=AP_ORIGIN;
            auto witness=first.intersect(ray(apO,w,.0002f,1e20f),scene,255);
            uint id=0;
            if(witness.type!=intersection_type::none)
                id=beams.b[beams.starts[witness.instance_id]+witness.geometry_id].first/3+witness.primitive_id+1;
            uint bin=!id&&!AP_HIT.hit?1:(!id||!AP_HIT.hit)?2:id==AP_HIT.apID?3:
                witness.distance>length(AP_HIT.p-apO)+.001f?5:4;
            atomic_fetch_add_explicit(beams.apCounts+bin,1u,memory_order_relaxed);
        }
#endif
'''.replace('AP_ORIGIN',o).replace('AP_HIT',l))
    after('world.mm','    Texture owners;', ' id<MTLBuffer> apCounts;')
    after('world.mm','            owners=texture(MTLPixelFormatR32Uint,W,H);','''
            apCounts=[dev newBufferWithLength:4ull*(16+16384*(15+72)) options:MTLResourceStorageModeShared];
            check(apCounts!=nil,@"aperture audit buffer");''')
    after('world.mm','        if(resolve)[enc setFragmentTexture:owners atIndex:12];','''
        if(resolve){
            memset(apCounts.contents,0,apCounts.length);
            [enc setFragmentBuffer:apCounts offset:0 atIndex:28];
        }''')
    after('world.mm','        engine.beams.collect();','''
        FILE *ap=fopen(getenv("ASPECT_APERTURE_AUDIT"),"ab");
        check(ap&&fwrite(engine.apCounts.contents,engine.apCounts.length,1,ap)==1,@"audit write");
        fclose(ap);''')
    M.cached_build(['sh',e/'build.sh'],check=True)
def metrics(rows):
    n=len(rows)
    if not n:return dict(samples=0)
    need(np.isfinite(rows).all(),'nonfinite diagnostic')
    ref=rows[:,1:3,:3];x=rows[:,8:,:3];y=ref.mean(1)
    e=x-y[:,None,:];bias=e.mean(1)
    def rms(z):return np.sqrt(np.mean(z*z)) if z.size else 0
    def misses(ix):return np.count_nonzero((x[ix]<=0).all(-1))
    lit=rows[:,1,3];thin=(lit>0)&(lit<=16);pen=(lit>0)&(lit<2048)
    dark=lit==0
    need(np.all(rows[:,5,3]==2048),'incomplete reference')
    floor=.5*rms(ref[:,0]-ref[:,1])
    sigma=rms(np.std(x,axis=1,ddof=1))
    # Paired launch uncertainty, descriptive only with correlated states.
    shift=bias.mean(axis=-1)
    z=dict(samples=n,lit=int(lit.sum()),tested=n*2048,excluded=int(rows[:,2,3].sum()),
           falseDead=int(rows[:,3,3].sum()),viol=int(rows[:,4,2].sum()),
           cv=int(rows[:,4,3].sum()),positive=rows[:,4,0].sum(),negative=rows[:,4,1].sum(),
           reference=y.mean(),bound=rows[:,3,:3].mean(),mass=rows[:,0,3].mean(),
           shift=shift.mean(),se=np.std(shift)/np.sqrt(n),floor=floor,sigma=sigma,
           rms=rms(e),meanError=rms(bias),worst=abs(e).max(),
           pen=int(pen.sum()),penRms=rms(e[pen]),thin=int(thin.sum()),miss=misses(thin),
           thinRms=rms(e[thin]),dark=int(dark.sum()),darkRms=rms(e[dark]),
           below=int(np.any(x<0,-1).sum()))
    return {k:float(f'{v:.8g}') if isinstance(v,(float,np.floating)) else int(v) for k,v in z.items()}
def replay(d,frame,o,v):
    import visibility_transfer
    visibility_transfer.triangles(d,run.load(d/'sphere/scene.json'),frame)
    t=np.fromfile(d/'mesh','<f4').reshape(-1,3,3).astype(float)
    length=np.linalg.norm(v);w=v/length
    hits=[]
    for j in range(0,len(t),8192):
        A,B,C=t[j:j+8192].transpose(1,0,2)
        e=B-A;f=C-A;r=o-A;h=np.cross(w,f);g=np.cross(r,e)
        dot=lambda x,y:np.sum(x*y,axis=1)
        det=dot(e,h)
        with np.errstate(divide='ignore',invalid='ignore'):
            u=dot(r,h)/det;b=dot(w,g)/det;z=dot(f,g)/det
        hit=(u>=0)&(b>=0)&(u+b<=1)&(z>=.0002)&(z<=length-.0004)
        hits.extend(z[hit])
    return len(hits),min(hits,default=None)
def audit(d,k,n,verify):
    e=d/('audit'+k);shutil.copytree(path_for(d,k),e);instrument(e)
    path=d/'sample.bin'
    os.environ['ASPECT_APERTURE_AUDIT']=str(path)
    save=['--save-frame','0'] if verify else []
    launch(d,e,k,'count'+k,n,save)
    delta={}
    if verify:
        launch(d,path_for(d,k),k,'verify'+k,1,save)
        a,b=[run.rgb(d/(v+k)/'000000.png').astype('i2') for v in ('verify','count')]
        delta=dict(verifyChanged=int(np.any(a!=b,axis=2).sum()),verifyPeak=int(abs(a-b).max()))
    try:buf=np.fromfile(path,'u4').reshape(n,-1)
    finally:path.unlink(missing_ok=True)
    need(buf.shape[1]==16+16384*(15+72) and max(buf[:,0])<=16384,'audit overflow')
    counts=buf[:,16:16+15*16384].reshape(n,2,8192,15).sum((0,2))
    samples=[]
    for pose,(x,frame) in enumerate(zip(buf,run.load(d/'track.json'))):
        r=x[16+15*16384:].view('f4').reshape(-1,18,4)[:x[0]].astype(float)
        power=np.array([v['power'] for v in frame['lights']])[r[:,0,2].astype(int)]
        scale=power*(2/np.pi)/((r[:,6,:3]**2).sum(1)*(2-r[:,7,3]))[:,None]
        r[:,1:4,:3]*=scale[:,None]
        bad=np.nonzero(r[:,3,3])[0]
        if len(bad):
            witness=r[bad[0],16:18,:3]
            log('excluded but open',k,pose,witness.tolist(),replay(d,frame,*witness))
        r=r[:,:16]
        r[:,8:,:3]*=scale[:,None]
        r[:,5,:3]*=scale
        r[:,4,:2]*=scale[:,0,None]
        samples.append(r)
    sample=np.concatenate(samples)
    rows={}
    for i,c in enumerate(counts):
        if not c[0]:continue
        r=sample[sample[:,0,1]==1-i]
        need(len(r)==c[11],'record count')
        row=dict(zip('requests rays hits shade learned declines empty split probes mass4096 thinBands sampled nolink depth side'.split(),map(int,c)))
        row.update(metrics(r));row.update(delta)
        first=metrics(samples[0][samples[0][:,0,1]==1-i])
        row.update({'first'+j:first[j] for j in ('samples','rms','sigma','floor','shift','se','thin','miss') if j in first})
        if i:row.update(zip('orderedMiss disagreeHit sameOwner otherOwner fartherOwner'.split(),map(int,buf[:,1:6].sum(0))))
        if k[0] in 'ijkudngx' and len(r):
            ring=r[:,5,:3]
            rms=lambda a:float(f'{np.sqrt(np.mean(a*a)):.8g}')
            row.update(ringRadial=rms(ring-r[:,1:3,:3].mean(1)),ringAngular=rms(r[:,8,:3]-ring))
        key=k+('-secondary' if i else '')
        rows[key]=row;log('audit',key,row)
    need(rows,'no changed readers')
    return rows
def launch(d,e,k,out,n,extra=()):
    raw=subprocess.check_output([e/'world','--scene',d/'sphere/scene.json','--frames',d/'track.json',
       '--count',str(n),'--out',d/out,*run.MODES[k].split(),*extra],text=True)
    need('native=3840x2160' in raw and 'shadow_maps=0' in raw,'wrong resolution/optics')
    if '--no-reflect' in run.MODES[k] and '--bypass' in run.MODES[k]:
        need(all(x in raw for x in ('reflection=0','glass=0','indirect=disabled')),'unexpected secondary')
    return raw
def main(d):
    t=argparse.ArgumentParser(description=__doc__)
    t.add_argument('scene',choices=('town','second','sponza'))
    t.add_argument('--packet',type=Path)
    t.add_argument('--modes',default='')
    t.add_argument('--smoke',default='')
    t.add_argument('--audit',default='')
    t.add_argument('--verify',default='')
    t.add_argument('--compare',default='')
    t.add_argument('--stages',default='')
    t.add_argument('--images',default='')
    t.add_argument('--secondary',action='store_true')
    t.add_argument('--indirect',action='store_true')
    t.add_argument('--secondary-only',action='store_true')
    t.add_argument('--frames',type=int,default=4)
    t.add_argument('--audit-frames',type=int,default=2)
    t.add_argument('--orders',type=int,choices=(1,2),default=2)
    t.add_argument('--bands',type=int,default=4)
    t.add_argument('--radius',type=float,default=1)
    t.add_argument('--table',type=Path)
    t.add_argument('--plate',type=Path)
    a=t.parse_args()
    if a.indirect:a.secondary=True
    keys=list(dict.fromkeys(' '.join([a.modes,a.smoke,a.audit,a.stages,a.images,a.compare]).split()))
    need(keys and all(re.fullmatch('[HNSacnbertflijkudvgyxzh][0-9]+',k) for k in keys),'unknown mode')
    log('start',p.p.power())
    track,xy=p.prepare(d,a,['H64']+[k for k in keys if k[0] in 'NS'])
    for k in keys:
        own=k[0] in modes
        if own:run.MODES[k]=run.MODES['H64']
        e=path_for(d,k);shutil.copytree(p.exe(d,'H64' if own else k).parent,e)
        if own:
            patch(e,k,a)
            if a.secondary_only:
                need(a.secondary,'secondary route required')
                M.edit(e,'domain.metal','(g.primaryClear||AP_SECONDARY)','(!g.primaryClear&&AP_SECONDARY)')
        if a.indirect:run.MODES[k]=run.MODES[k].replace(' --bypass',' --surface-bounce 1 --donor-sky')
        elif a.secondary:run.MODES[k]=run.MODES[k].replace(' --no-reflect','')
    p.exe=pa.exe=lambda d,k:path_for(d,k)/'world'
    a.original=track
    poses=(0,1,2,3) if a.scene=='sponza' else (0,1,5,6)
    frames=run.load(d/'track.json')
    if a.radius!=1:
        for f in frames:
            for light in f['lights']:light['radius']*=a.radius
    run.put(d/'track.json',[frames[track.index(i)] for i in poses])
    for k in a.smoke.split():
        raw=launch(d,path_for(d,k),k,'smoke'+k,1)
        log('smoke',k,[x[:200] for x in raw.splitlines() if 'reflection=' in x])
    def table(tag,rows):
        if a.table:M.table(a.table.with_name(a.table.stem+'_'+tag+'.csv'),rows)
    if a.modes:
        paid=a.modes.split()
        rows={k:dict(scene=a.scene,bands=a.bands,radius=a.radius,secondary=int(a.secondary)) for k in paid}
        p.timing(d,a,paid,poses,rows,{})
    if a.stages:table('stages',pa.stages(d,a.stages.split(),a))
    records={}
    for k in a.audit.split():
        records.update(audit(d,k,a.audit_frames,k in a.verify.split()));table('audit',records)
    if a.compare:
        rows={};keys=a.compare.split()
        for j,k in enumerate(keys):
            q=run.invoke(path_for(d,k)/'world',d/'sphere',k,2,0,d/f'delta{j}',[0,1],frames=d/'track.json')
            z=np.stack([q[i] for i in range(2)]).astype('i2')
            if not j:base=z
            against=previous if j and keys[j-1]==k else base
            e=z-against
            previous=z
            i,v,u,_=np.unravel_index(abs(e).argmax(),e.shape)
            row=dict(changed=int(np.any(e!=0,axis=3).sum()),peak=int(abs(e).max()),
                     peakMotion=int(abs(e[1]-e[0]).max()),site=f'{i} {u} {v}')
            row['siteRGB']=' '.join(map(str,np.r_[against[i,v,u],z[i,v,u]]))
            row.update(zip(('rms','motion'),np.round(run.pair_rms(e.astype('f4')),7)))
            rows[str(j)+k]=row;log('paid delta',j,k,row)
            table('delta',rows)
    if a.images:
        import surviving_images
        table('image',surviving_images.measure(d,a,poses,xy,frames))
    log('end',p.p.power())
if __name__=='__main__':sys.exit(scratch.managed(main))
