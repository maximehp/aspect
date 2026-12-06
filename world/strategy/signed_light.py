"""Linear and operation measurements, separate from complete image timings."""
import sys,os
sys.dont_write_bytecode=True
from collective_light import (np,math,run,need,log,subprocess,re,argparse,scratch,modes,comparison,json)
import aperture_replay

def method(m):
    return m-100 if m>=100 else m

def indexed(m):
    return method(m) in (0,13,16,17)

def options(m,n):
    k=method(m)
    return (run.MODES['cap16' if indexed(m) else 'opaque16'].replace('samples 16','samples '+str(n))+
        (f' --emitter-method {16 if k==17 else k}' if k>0 else '')+
        (' --emitter-coherent' if m>=100 else ''))

def environment(m,**extra):
    return dict(os.environ,ASPECT_RADIAL_ABLATION=str(int(method(m)==17)),**extra)

def install(folder,extend,paired=False):
    def modify(edit):
        edit('world.mm','            if(sourceMethod){',r'''            if(sourceMethod){
                if(getenv("ASPECT_RADIAL_ABLATION")&&atoi(getenv("ASPECT_RADIAL_ABLATION")))
                    shader=[@"#define NO_RADIAL 1\n" stringByAppendingString:shader];''')
        # Keep discovery, whole classifications, no-hit branch and nominal
        # budget. Replace only partial-interval integration at its consumer.
        edit('source_partial.metal','    float3 sum=0,repair=0;','''#ifdef NO_RADIAL
    float3 qmc=0;
    for(uint j=0;j<EMITTER_COUNT;j++)qmc+=sourceSample(scene,g,masked,a,sourceSite(j,EMITTER_COUNT,seed));
    return qmc/float(EMITTER_COUNT);
#endif
    float3 sum=0,repair=0;''')
        if extend is not None:extend(edit)
    if paired:
        def edit(name,old,new):
            p=folder/name;s=p.read_text()
            need(s.count(old)==1,'pair anchor '+old);p.write_text(s.replace(old,new))
        modify(edit)
        subprocess.run(['sh',folder/'build.sh'],check=True)
    else:aperture_replay.install(folder,modify)

def subset_clock(edit):
    # External conditional operation. The offline mask only selects
    # which native inputs to replay. Methods cannot see or reuse its proof.
    edit('world.mm','    void replay(bool rebuild){',"""    int selected=0;
    void replay(bool rebuild){
        if(!selected&&!rebuild&&getenv("ASPECT_SUBSET")){
            FILE *f=fopen(getenv("ASPECT_SUBSET"),"rb");check(f,@"subset");
            selected=int(fread(records.contents,96,1920*1088,f));
            check(fgetc(f)==EOF&&!ferror(f),@"bad subset records");
            fclose(f);check(selected,@"empty subset");
            memset((char*)records.contents+96*selected,0,records.length-96*selected);
        }""")
    edit('world.mm','MTLSizeMake(1920,1088,1)','MTLSizeMake(1920,selected?(selected+1919)/1920:1088,1)')
    edit('world.mm','j<1920*1088;j++','j<(selected?:1920*1088);j++')
    edit('world.mm','engine.replay(false);if(engine.aperture)engine.replay(true);',
         'for(int rep=0;rep<25;rep++){engine.replay(false);if(engine.aperture)engine.replay(true);}')

def subset_find(edit):
    overlap_test(edit)
    edit('beams.metal','device float4 *record;', 'device float4 *extra;device float4 *record;')
    edit('world.metal','BeamReader beams={slot,','BeamReader beams={nullptr,slot,')
    edit('finite.metal','BeamReader g={nullptr,table','out[i]=0;BeamReader g={out+i,nullptr,table')
    edit('finite.metal','out[i]=float4(L,s[0].w);','out[i]=float4(L,out[i].z);')
    edit('world.mm','auto p=(float4*)colors.contents;', """auto p=(float4*)colors.contents;
        FILE *f=fopen(getenv("ASPECT_SUBSET"),"wb");check(f,@"subset");
        for(uint i=0;i<1920*1088;i++)if(p[i].w>0)fwrite((char*)records.contents+96*i,96,1,f);
        fclose(f);""")

def subset(d,methods,counts):
    selection=str(d/'selection')
    def launch(e,m,n):
        return subprocess.check_output([e,*options(m,n).split(),'--scene',d/'sphere/scene.json',
            '--count','1','--out',d/f'sub{e.parent.name}{m}n{n}'],text=True,env=environment(m,ASPECT_SUBSET=selection))
    run.build(d/'find');install(d/'find',subset_find)
    launch(d/'find/world',10,4)
    size=(d/'selection').stat().st_size//96;log('selected',size)
    install(d/'engine',subset_clock)
    for n in counts:
        for m in methods:
            log('power',subprocess.check_output(['pmset','-g','batt'],text=True).splitlines()[0]);s=launch(d/'engine/world',m,n)
            for rebuild in ([0,1] if indexed(m) else [0]):
                a=np.array(re.findall(rf'^replay {rebuild} (\S+) (\S+) (\S+)',s,re.M),float)
                need(len(a)==25 and np.isfinite(a).all() and (a[:,1]==size).all(),'empty subset')
                log('subset',m,n,rebuild,a[1:].mean(0),np.percentile(a[1:,0],[50,95]))

def setup(edit):
    edit('source_partial.metal','    if(ids.y!=uint(-1))B=inwardCone(g,a,ids.y,batches.y);',
         '    if(ids.y!=uint(-1))B=inwardCone(g,a,ids.y,batches.y);return A.u+A.v+A.z+B.u+B.v+B.z;')
    edit('source_partial.metal','    if(ids.x==uint(-1))return conventionalSource(scene,g,masked,a,seed);',
         '    if(ids.x==uint(-1))return float3(0);')
    edit('source_partial.metal','        uint count=max(2u,uint(EMITTER_COUNT)/16);','        return base;uint count=max(2u,uint(EMITTER_COUNT)/16);')

    # Diagnostic checksum uses every coefficient. Compilation and register
    # allocation change, so compare to full replay without subtracting.
    edit('source_partial.metal','        uint n=max(1u,uint(EMITTER_COUNT)/32);','''        return C+float(shape);
        uint n=max(1u,uint(EMITTER_COUNT)/32);''')
    edit('source_partial.metal','    // Even whole-block', '''    return A.u+A.v+A.z+B.u+B.v+B.z+base;
    // Even whole-block''')
    edit('source_partial.metal','    uint n=max(2u,uint(EMITTER_COUNT)/8);','''    return base;
    uint n=max(2u,uint(EMITTER_COUNT)/8);''')
    edit('source_partial.metal','    uint count=EMITTER_COUNT;', '''    return base*mass+dot(a0.lo+a1.lo+a0.hi+a1.hi,float4(1));
    uint count=EMITTER_COUNT;''')

def overlap_test(edit):
    # Independently intersect the actual displaced finite segment against
    # both pilot triangles. This detects overlapping support, not ordering.
    edit('source_partial.metal','inline float3 partialSource(','''inline bool crosses(BeamReader g,SourceCap a,uint j,uint batch,float3 w){
        float3 off=g.b[batch].d.offset.xyz-a.origin;
        float3 x=float3(g.v[g.ix[j]].p)+off,y=float3(g.v[g.ix[j+1]].p)+off,z=float3(g.v[g.ix[j+2]].p)+off;
        float3 n=cross(y-x,z-x);
        float u=dot(n,x)/dot(n,w);
        float len=length(w);
        if(!(u*len>.0002f && (1-u)*len>.0004f))return false;
        float3 h=u*w;
        return dot(cross(y-x,h-x),n)>0&&dot(cross(z-y,h-y),n)>0&&dot(cross(x-z,h-z),n)>0;
    }
    inline float3 partialSource(''')
    edit('source_partial.metal','    seed=sourceHash(seed+0x3c6ef372u);','''    if(SOURCE_METHOD==10&&g.extra!=nullptr&&ids.y!=uint(-1)){
        float2 t=sourceSite(0,1,sourceHash(seed+173u));float phi=t.y*2*M_PI_F;
        float3 w;float3 seg=sourceSegment(a,t.x,sqrt(t.x)*(cos(phi)*a.X+sin(phi)*a.Y),w);
        if(crosses(g,a,ids.x,batches.x,seg)&&crosses(g,a,ids.y,batches.y,seg))g.extra[0].z+=1;
    }
    seed=sourceHash(seed+0x3c6ef372u);''')

def diagnostic(edit):
    overlap_test(edit)
    dark="""{float3 test=sourceSample(scene,g,masked,a,sourceSite(0,1,seed));
        if(g.extra!=nullptr)*g.extra+=float4(1,any(test>0),0,0);
        return test;}"""
    edit('source_partial.metal','if(shape==3)return sourceSample(scene,g,masked,a,sourceSite(0,1,seed));','if(shape==3)'+dark)
    edit('source_partial.metal','        return sourceSample(scene,g,masked,a,sourceSite(0,1,seed));','        '+dark)
    edit('source_partial.metal','        uint count=max(2u,uint(EMITTER_COUNT)/16);',
         '        if(g.extra!=nullptr)g.extra[0].x+=16;uint count=max(2u,uint(EMITTER_COUNT)/16);')
    edit('source_partial.metal','    float3 sum=0,repair=0;',
         '    if(g.extra!=nullptr)g.extra[0].x+=256;float3 sum=0,repair=0;')
    edit('source_partial.metal','            repair=sourceDisk(scene,a,uv.x,sqrt(uv.x)*axis);',
         '            {repair=sourceDisk(scene,a,uv.x,sqrt(uv.x)*axis);if(g.extra!=nullptr)*g.extra+=float4(0,0,1,any(repair>0));}')
    edit('source_partial.metal','    if(ids.x==uint(-1))return conventionalSource(scene,g,masked,a,seed);',
         '    if(ids.x==uint(-1)){if(g.extra!=nullptr)g.extra[0].x+=4096*EMITTER_COUNT;return conventionalSource(scene,g,masked,a,seed);}')
    edit('source_partial.metal','        sum+=mass*sourceDisk','        if(g.extra!=nullptr)g.extra[0].x+=4096;sum+=mass*sourceDisk')
    edit('source_partial.metal','    if(a.inside||a.r2>.25f*a.d2)return conventionalSource(scene,g,masked,a,seed);',
         '    if(a.inside||a.r2>.25f*a.d2){if(SOURCE_METHOD==16&&g.extra!=nullptr)g.extra[0].x+=4096*EMITTER_COUNT;return conventionalSource(scene,g,masked,a,seed);}')
    # Restrict to 120 x 68 dispersed native receiver records. Each of 128
    # work items independently shifts the same continuous integral.
    edit('beams.metal','device float4 *record;', 'device float4 *extra;uint salt;device float4 *record;')
    edit('world.metal','BeamReader beams={slot,','BeamReader beams={nullptr,0,slot,')
    edit('finite.metal','kernel void replay(', """inline uint replaySalt(uint x){
        x^=x>>16;x*=0x85ebca6bu;x^=x>>13;x*=0xc2b2ae35u;
        return x^(x>>16);
    }
    kernel void replay(""")
    edit('finite.metal','BeamReader g={nullptr,table','BeamReader g={out+2*i+1,replaySalt(pos.y+1),nullptr,table')
    edit('finite.metal','sourceHash(sourceHash(light)+SOURCE_SEED);','sourceHash((sourceHash(light)+SOURCE_SEED)^g.salt);')
    edit('finite.metal','^SOURCE_SEED);','^SOURCE_SEED^g.salt);')
    edit('finite.metal','uint i=pos.y*1920+pos.x;','uint i=pos.y*8160+pos.x;out[2*i+1]=0;')
    edit('finite.metal','records+6*i;', 'records+6*(16*((pos.x/120)*1920+pos.x%120));')
    edit('finite.metal','out[i]=float4(L','out[2*i]=float4(L')
    edit('world.mm','    void replay(bool rebuild){',"""    void replay(bool rebuild){
        if(getenv("ASPECT_RECEIVERS")){
            const char *name=getenv("ASPECT_RECEIVERS");
            bool read=[NSFileManager.defaultManager fileExistsAtPath:[NSString stringWithUTF8String:name]];
            FILE *f=fopen(name,read?"rb":"wb");check(f,@"receiver file");
            for(uint i=0;i<8160;i++){
                auto p=(char*)records.contents+96*16*((i/120)*1920+i%120);
                check((read?fread(p,96,1,f):fwrite(p,96,1,f))==1,@"receiver record");
            }
            fclose(f);
        }""")
    edit('world.mm','MTLSizeMake(1920,1088,1)','MTLSizeMake(8160,128,1)')
    edit('world.mm','auto p=(float4*)colors.contents;', '''if(getenv("ASPECT_LINEAR")){
            FILE *file=fopen(getenv("ASPECT_LINEAR"),"wb");check(file,@"linear file");
            check(fwrite(colors.contents,32,8160*128,file)==8160*128,@"linear write");fclose(file);
        }
        auto p=(float4*)colors.contents;''')
    edit('source_partial.metal','total+=visible*base+weight*correction;',"""if(g.extra!=nullptr)*g.extra+=float4(any(correction<0),any(correction>0),0,ids.y!=uint(-1))/float(n);
        total+=visible*base+weight*correction;""")
    edit('source_partial.metal','return mass*base+correction/float(count);','''if(g.extra!=nullptr)*g.extra+=float4(any(correction<0),any(correction>0),0,ids.y!=uint(-1));
    return mass*base+correction/float(count);''')
    # For isolated two-shutter checks use the identical centre ray on a
    # front-facing receiver with a known diffuse dielectric material.
    edit('finite.metal','    out[2*i]=float4(L,s[0].w);','''    if(a.lightCount==1){
        g.salt=replaySalt(i+1);*g.extra=0;
        L=sphereResponse(scene,g,false,0,float3(0),.4f,float3(10),float3(0,0,4),
            float3(0,0,-1),float3(0,0,-1),float3(0,0,-1),float3(1),float3(.04f),1);
        out[2*i]=float4(L,1);
    }else out[2*i]=float4(L,s[0].w);''')

def acquire(e,d,m,n,tag,scene='sphere',pose=0):
    path=d/'linear'
    args=[e,*options(m,n).split(),'--scene',d/scene/'scene.json','--start',str(pose),
          '--count','1','--out',d/tag]
    if tag in ('reference','overlap'):args+=['--emitter-seed','103927' if tag=='reference' else '420713']
    env=environment(m,ASPECT_LINEAR=str(path))
    if scene=='sphere':env['ASPECT_RECEIVERS']=str(d/'receivers')
    subprocess.run(args,env=env,stdout=subprocess.DEVNULL,check=True)
    a=np.fromfile(path,'<f').reshape(128,8160,8);path.unlink()
    need(np.isfinite(a).all(),'nonfinite')
    return a

def linear(e,d,methods,counts):
    ref=acquire(e,d,1,256,'reference')
    keep=ref[0,:,3]>0
    truth=ref[:,keep,:3].mean(0,dtype=float)
    log('reference count, split RMS',keep.sum(),np.mean(((truth-ref[:64,keep,:3].mean(0))**2))**.5)
    subjects=acquire(e,d,10,8,'overlap')[:,keep,:]
    mixed=subjects[:,:,7].mean(0)>.2
    both=subjects[:,:,6].max(0)>0
    need(both.any(),'empty crossing subset')
    log('observed same-segment overlap',both.sum())
    log('multiple pilot owners on >20% of replicates',mixed.sum())
    for n in counts:
        errors={}
        for m in methods:
            a=acquire(e,d,m,n,f'lin{m}n{n}')
            need(np.array_equal(keep,a[0,:,3]>0),'receiver mismatch')
            if method(m)==16:
                tag=a[:,keep,4].astype('i')
                log('dark checks / clear / radial / positive dark / repair / positive repair',
                    (tag%16).sum(),((tag//16)%16).sum(),((tag//256)%16).sum(),a[:,keep,5:].sum((0,1),dtype=float))
                candidates=(tag%16)+((tag//16)%16)*max(2,n//16)+(tag//4096)+a[:,keep,6]
                log('scheduled production per active two-light record, excluding pilots',candidates.mean())
            x=a[:,keep,:3].astype(float)
            errors[m]=np.array([np.mean((x[:,mask]-truth[mask])**2,axis=(1,2)) for mask in (keep[keep],mixed,both)])
            def scores(mask):
                return np.round([np.mean(y*y)**.5 for y in (
                    (x-truth)[:,mask],(x-x.mean(0))[:,mask],(x.mean(0)-truth)[mask])],7)
            log('linear',m,n,'all/multi/overlap total spread meanErr',scores(True),scores(mixed),scores(both),
                'aux per record',a[:,keep,4:].mean((0,1)))

        if 1 in errors:
            # Paired whole-shift resampling. Conditional on these sites,
            # estimated reference, and seeds. No independence across pixels.
            rows=np.random.default_rng(20261204).integers(0,128,(2000,128))
            for m in methods:
                ratio=errors[1][:,rows].mean(-1)/errors[m][:,rows].mean(-1)
                log('MSE ratio QMC / method',m,np.round(np.percentile(ratio,[2.5,97.5],axis=1),3))

def shutters(e,d,methods):
    p=d/'slit';p.mkdir()
    # Two opposing opaque shutters at the same depth. The visible set is
    # one narrow gap, one broad gap, or empty when the shutters overlap.
    v=[(x,y,4) for y in (-1,1) for x in (-1,1)]+[(0,-8,2),(0,8,2),(-8,0,2),(0,-8,2),(8,0,2),(0,8,2)]
    np.array([(*q,0,0,-1,0,0) for q in v],'<f').tofile(p/'vertices.bin')
    np.array([0,2,1,2,3,1,4,5,6,7,8,9],'<u4').tofile(p/'indices.bin')
    mat=dict(base=[1]*4,roughness=1,metallic=0,cutoff=-1,emissive=[0]*3)
    scene=dict(materials=[mat],draws=[dict(first=f,count=n,material=0,object=i) for i,(f,n) in enumerate([(0,6),(6,3),(9,3)])])
    (p/'scene.json').write_text(json.dumps(scene))
    gaps=[(-.075,.09),(.057,.06),(.04,-.02)]
    fs=[dict(eye=[0,0,3.5],forward=[0,0,1],right=[.03,0,0],up=[0,.016875,0],tint=[1]*3,ambient=[0]*3,
             lights=[dict(position=[0,0,0],radius=.4,power=[10]*3)],offsets=[[0]*3,[lo,0,0],[hi,0,0]]) for lo,hi in gaps]
    (p/'frames.json').write_text(json.dumps(fs))
    c=math.sqrt(.99);mu=c+(1-c)*(np.arange(262144)+.5)/262144
    t=4*mu-np.sqrt(.16-16*(1-mu*mu));rho=t*np.sqrt(1-mu*mu)*(2-.0003)/(t*mu-.0003)
    F=.04+.96*(1-np.sqrt((1+mu)*.5))**5
    L=20/(math.pi*.16)*(1-c)*mu*(1-F+F*.5/(mu+1))
    for i,(lo,hi) in enumerate(gaps):
        ref=np.mean(L*np.maximum(0,np.arccos(np.clip(lo/rho,-1,1))-np.arccos(np.clip(hi/rho,-1,1)))/math.pi)
        log('shutter',i,ref)
        for m in methods:
            a=acquire(e,d,m,16,f'gap{i}m{m}','slit',i).reshape(-1,8)
            x=a[:,0].astype(float)
            log(m,'mean sd nominalSE range clippedMean diagnostics',x.mean(),x.std(),x.std()/np.sqrt(len(x)),x.min(),x.max(),np.maximum(x,0).mean(),a[:,4:].mean(0,dtype=float))

def operation(e,d,methods,counts):
    for n in counts:
        for m in methods:
            log('power',subprocess.check_output(['pmset','-g','batt'],text=True).splitlines()[0]);s=subprocess.check_output([e,*options(m,n).split(),'--scene',d/'sphere/scene.json','--count','17','--out',d/f'op{m}n{n}'],text=True,env=environment(m))
            for rebuild in ([0,1] if indexed(m) else [0]):
                a=np.array(re.findall(rf'^replay {rebuild} (\S+) (\S+) (\S+)',s,re.M),float)
                need(len(a)==17 and np.isfinite(a).all() and (a[:,1]>0).all(),'empty replay')
                log('operation',m,n,rebuild,a[1:].mean(0),np.percentile(a[1:,0],[50,95]))

def paired(d,methods,counts):
    install(d/'engine',None,paired=True)
    states=(*range(8),*range(25,33),*range(48,56))
    fs=run.load(d/'sphere/frames.json')
    track=d/'track.json';track.write_text(json.dumps([fs[i] for i in states]))
    rows={}
    for n in counts:
        for r,order in enumerate((methods,methods[::-1])):
            for m in order:
                key=f'paired{m}n{n}'
                run.MODES[key]=options(m,n)+(' --emitter-seed 37' if m>0 else '')
                os.environ['ASPECT_RADIAL_ABLATION']=str(int(method(m)==17))
                path=d/f'{key}pass{r}'
                q=run.invoke(d/'engine/world',d/'sphere',key,len(states),0,path,frames=track)
                log('pass',m,n,r,q['mean'],q['gpu'],q['metal'],[s.splitlines()[0] for s in q['power']])
                a=run.read(path/'frames.csv')
                dt=np.diff([float(a[0]['begin_us'])]+[float(z['done_us']) for z in a])/1000
                rows.setdefault(key,[]).append(dt)
    for k,x in rows.items():
        log(k,np.mean(x),1000/np.mean(x),np.percentile(x,[50,95,99]))

def algebra():
    # Independent double-precision check of the inward bound with displaced
    # launches. Random triangles stay strictly between receiver and emitter.
    rng=np.random.default_rng(121)
    count=0;cross=0;hidden=0;miss=0
    for _ in range(128):
        d=rng.uniform(1,8);r=d*rng.uniform(.001,.4)
        delta=rng.normal(size=3);delta*=.0003/np.linalg.norm(delta)
        c=np.sqrt(1-(r/d)**2);cap=1-c
        phi=rng.random(1024)*(2*np.pi);az=np.stack((np.cos(phi),np.sin(phi),np.zeros_like(phi)),1)
        q=rng.random(1024);mu=1-q*cap
        k=np.array([0.,0.,1.])
        w=mu[:,None]*k+np.sqrt(1-mu**2)[:,None]*az
        t=d*mu-np.sqrt(np.maximum(0,r*r-d*d*(1-mu*mu)))
        seg=w*t[:,None]-delta
        intervals=[];actual=[]
        for layer in (.21,.49):
            z=d*layer
            v=np.column_stack((rng.uniform(-2,2,(3,2))*r*layer,np.full(3,z)))
            x,y,b=v-delta
            E=np.array([np.cross(x,y),np.cross(y,b),np.cross(b,x)])*np.sign(x@np.cross(y,b))
            f=(az@E.T)*(r/d/c);offset=E@delta
            root=-(E@k-np.maximum(offset/((d-r)*c),offset/d))/f
            lo=np.maximum(0,np.max(np.where(f>0,root,0),axis=1))
            hi=np.minimum(1,np.min(np.where(f<0,root,1),axis=1))
            def radial(a):
                a=np.clip(a,0,1)
                return (1-1/np.sqrt(1+(a*r/d/c)**2))/cap
            intervals.append((q>radial(lo))&(q<radial(hi)))
            # Intersect with z plane and solve 2D barycentrics, independent
            # of the homogeneous edge representation.
            p=delta[:2]+(z-delta[2])*seg[:,:2]/seg[:,2,None]
            uv=(p-v[0,:2])@np.linalg.inv(v[1:,:2]-v[0,:2])
            actual.append(np.all(uv>0,axis=1)&(uv.sum(1)<1))
            need(not np.any(intervals[-1]&~actual[-1]),'invalid inward exclusion')
        count+=len(q);cross+=np.count_nonzero(actual[0]&actual[1])
        mask=intervals[0]|intervals[1];hidden+=np.count_nonzero(mask)
        miss+=np.count_nonzero((actual[0]|actual[1])&~mask)
    need(cross>0 and hidden>0 and miss>0,'missing nontrivial support')
    log('double inward check segments, two blockers, inward exclusions, remaining blockers',count,cross,hidden,miss)

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['operation','setup','linear','shutters','subset','algebra','paired'])
    p.add_argument('--methods',nargs='+',type=int,default=[1,2,3,10,11,12,13,14,15,16])
    p.add_argument('--counts',nargs='+',type=int,default=[16,64])
    a=p.parse_args()
    if a.action=='algebra':return algebra()
    modes(d);run.build(d/'engine');e=d/'engine/world'
    log('source',comparison.fingerprint(run.files(e.parent)))
    if a.action=='setup':need(all(m>=10 for m in a.methods),'select hybrid methods for setup')
    if a.action=='paired':return paired(d,a.methods,a.counts)
    if a.action=='subset':return subset(d,a.methods,a.counts)
    install(e.parent,dict(operation=None,setup=setup).get(a.action,diagnostic))
    if a.action=='shutters':shutters(e,d,a.methods)
    elif a.action=='setup':operation(e,d,a.methods,a.counts)
    else:globals()[a.action](e,d,a.methods,a.counts)
if __name__=='__main__':sys.exit(scratch.managed(main))
