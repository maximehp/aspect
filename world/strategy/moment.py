"""Native direct response ablations. See MOMENT_PROTOCOL.md and MOMENT.md."""
import sys
sys.dont_write_bytecode=True
import domain_frontier as f,domain_confirm,domain_law,aperture_replay
from domain_frontier import (np,Path,os,shutil,subprocess,hashlib,csv,need,log,here,
                             argparse,scratch,run,comparison)
directOnly=False
primary='S16 S64 N16 N64 P64 U64 V16 V64 Q16 Q64 H16 H64'
extension='F64 D64 B64 A64 E64 W64'
default=primary+' '+extension
labels=dict(S='Hardware',N='Opening 36',P='Local moment',U='Pooled mask',V='Pooled moment',
            Q='Combined',H='Depth guard',J='Cold 44',K='Reuse 45',L='Optimized 46',F='Fused',D='Repair',A='Arc integral',E='Eight rings',W='Joint integral',B='Bounded material')
def edit(root,file,x,y):
    p=root/file;s=p.read_text()
    need(s.count(x)==1,'response anchor '+x)
    p.write_text(s.replace(x,y))
def build(d,src):
    d.mkdir()
    h=run.files(src)
    for n in h:shutil.copy2(src/n,d/n)
    need(h==run.files(d)==run.files(src),'source drift')
    subprocess.run(['sh',d/'build.sh'],check=True)
    run.put(d/'freeze.json',dict(source=h,binary=run.sha(d/'world')))
def install(d,k):
    if k=='B':
        mark='inline float3 domainResponse('
        edit(d,'domain.metal',mark,(here/'moment_bound.metal').read_text()+'\n'+mark)
        mark='    bool smooth=!a.inside'
        edit(d,'domain.metal',mark,'    if(!shape&&coefficientBound(a,radius,.02f))return boundedResponse(scene,a,m);\n'+mark)
        return
    if k in 'AEW':
        if k=='W':install(d,'Q')
        else:
            body=(here/'moment.metal').read_text().split('inline bool momentEstimate')[0]
            edit(d,'source.metal','#include "source_controls.metal"',body+'\n#include "source_controls.metal"')
        mark='inline float3 domainResponse('
        edit(d,'domain.metal',mark,(here/'moment_arc.metal').read_text()+'\n'+mark)
        mark='#if SOURCE_METHOD==32\n    if(!shape'
        n='min(8u,uint(EMITTER_COUNT))' if k=='E' else 'uint(EMITTER_COUNT)'
        edit(d,'domain.metal',mark,'    if(arcEligible(a,radius,shape))return arcResponse<true,true>(scene,a,m,'+n+');\n'+mark)
        return
    if k not in 'PUVQHFD':return
    edit(d,'beams.metal','    uint domainId;\n#endif\n};','    uint domainId;\n#endif\n    bool liveMoment;\n};')
    mark='    beams.domainId=1+uint(h.clip.x)/16+240*(uint(h.clip.y)/16);'
    edit(d,'world.metal','#if SOURCE_METHOD>=23\n'+mark,'    beams.liveMoment=!quad_is_helper_thread();\n#if SOURCE_METHOD>=23\n'+mark)
    pre=f'#define POOL {int(k!="P")}\n#define DEPTH {int(k=="H")}\n#define MASK_ONLY {int(k=="U")}\n'
    code=pre+(here/'moment.metal').read_text()
    if k in 'FD':
        code=f'#define REPAIR {int(k=="D")}\n'+code[:code.index('inline bool momentEstimate')]+(here/'moment_fused.metal').read_text()
    edit(d,'source.metal','#include "source_controls.metal"',code+'\n#include "source_controls.metal"')
    if k in 'UVFD':
        # Conventional controls. Exact ordinary spiral for ineligible callers.
        (d/'source_controls.metal').write_text('''
inline uint sourceHash(uint x){return x;} // seed is unused
inline float3 conventionalSource(instance_acceleration_structure scene,BeamReader g,
                               bool masked,SourceCap a,uint seed){
    float3 result;
    if(momentEstimate(scene,g,a,true,result))return result;
    float3 sum=0;
    for(uint j=0;j<EMITTER_COUNT;j++){
        float3 t=emitterRule[j];
        sum+=sourceDisk(scene,a,t.x,sqrt(t.x)*(t.y*a.X+t.z*a.Y));
    }
    return sum/float(EMITTER_COUNT);
}
''')
        if k in 'FD':
            p=d/'source_controls.metal'
            p.write_text(p.read_text().split('    float3 result;')[0]+'    return fusedResponse(scene,g,a);\n}\n')
    else:
        mark='    bool smooth=!a.inside'
        edit(d,'domain.metal',mark,'''    float3 momentResponse;
    if(momentEstimate(scene,g,a,!shape,momentResponse))return momentResponse;
'''+mark)

def flags(k):
    n=int(k[1:])
    if k[0] in 'UVFDag':return f.sf.options('J',n)
    return domain_law.options(-1 if k[0]=='S' else f.domain_ids[k[0]],n)
def binary(d,k):
    if k[0] in 'ag':return d/('adaptive'+k[0])/'world'
    return d/(k[0] if k[0] in 'PUVQHFDBAEW' else 'engine')/'world'
def setup(d,s,modes,src):
    f.domain_ids=dict(N=36,B=36,A=36,E=36,W=36,P=36,Q=36,H=36,J=44,K=45,L=46)
    f.labels.update(labels)
    f.flags=flags;f.binary=binary
    run.build=lambda q:build(q,src)
    # Reuse the historical source rewrites verbatim for the later
    # direct-only adaptive hardware controls. Isolate colliding names.
    controls=[k for k in modes if k[0] in 'ag']
    f.flags=lambda k:flags(k.lower())
    track,xy=f.setup(d,s,[k.upper() for k in controls])
    for key in set(k[0] for k in controls):(d/key.upper()).rename(d/('adaptive'+key))
    f.flags=flags
    for k in modes:run.MODES[k]=flags(k)
    for j in sorted({k[0] for k in modes}&set('PUVQHFDBAEW')):
        shutil.copytree(d/'engine',d/j)
        install(d/j,j)
    return track,xy
def table(path,rows):
    names=list(dict.fromkeys(k for r in rows.values() for k in r))
    with path.open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=['mode']+names,lineterminator='\n')
        w.writeheader();w.writerows(dict(mode=k,**r) for k,r in rows.items())
def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('actions',nargs='+')
    p.add_argument('--scene',choices=['town','second'],default='town')
    p.add_argument('--modes',default=default)
    p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    p.add_argument('--persistent',type=Path)
    p.add_argument('--table',type=Path)
    p.add_argument('--plate',type=Path)
    p.add_argument('--packed-table',type=Path)
    p.add_argument('--sensitivity',type=Path)
    p.add_argument('--direct',action='store_true',help='pass --no-reflect --no-glass on every route')
    p.add_argument('--also-direct',type=Path,help='reuse independent references for a separate direct image sweep in this table')
    p.add_argument('--direct-persistent',type=Path)
    global directOnly
    a=p.parse_args()
    directOnly=a.direct
    if a.direct:
        def direct_flags(fn):
            return lambda *args,**kwargs:fn(*args,**kwargs)+' --no-reflect --no-glass'
        # All calls, including the dense reference and the oracle, use the
        # same explicit optical switches. Paired mode runs direct last.
        domain_law.options=direct_flags(domain_law.options)
        f.sf.options=direct_flags(f.sf.options)
    if a.also_direct and not a.direct:
        need(a.actions==['images'] and a.scene=='second' and a.sensitivity,'paired Kitchen images only')
        # Cache only the common independent draws in RAM. The dense
        # World model must be rendered afresh with each return setting.
        cycles=f.finite.cycles;confirm=domain_confirm.reference;cache={}
        def shared(d,box=None):
            key=(tuple(f.finite.ids),box)
            if key not in cache:cache[key]=cycles(d,box)
            return cache[key]
        def confirmation(d,poses):
            if 'confirmation' not in cache:cache['confirmation']=confirm(d,poses)
            return cache['confirmation']
        f.finite.cycles=shared;domain_confirm.reference=confirmation
        try:
            for direct in (False,True):
                root=d/('single' if direct else 'legacy');root.mkdir()
                args=['images','--scene','second','--src',str(a.direct_persistent if direct and a.direct_persistent else a.src),'--modes',a.modes+(' a64 g64' if direct else '')]
                if direct:args+=['--direct']
                tablePath=a.also_direct if direct else a.table
                sensitivity=a.sensitivity.with_name('moment_direct_confirmation.csv') if direct else a.sensitivity
                args+=['--table',str(tablePath),'--sensitivity',str(sensitivity)]
                if a.plate:args+=['--plate',str(a.plate.with_name('moment-direct.png') if direct else a.plate)]
                companion=(a.direct_persistent or a.persistent) if direct else a.persistent
                if companion:args+=['--persistent',str(companion)]
                sys.argv=[sys.argv[0],*args]
                log('Kitchen direct only',direct)
                main(root)
        finally:
            f.finite.cycles=cycles;domain_confirm.reference=confirm
        return
    need(hashlib.sha256((here/'MOMENT_PROTOCOL.md').read_bytes()).hexdigest()=='dbbcbef31bf7e0174eca31c668baf62b012069885762bd97cb345376a092c1eb','protocol')
    if a.actions in (['shrink'],['event'],['transfer']):
        # Diagnostic for the one-light Kitchen edit. Force explicit CPU
        # mode without changing source geometry or camera projection.
        import occupied
        f.domain_scene.prepare(d)
        state=occupied.editSequence(d)[4]
        state['lights']=state['lights'][:1]
        state['lights'][0]['radius']*=.31
        if a.actions==['shrink']:run.put(d/'sphere/frames.json',[state])
        f.finite.ids=(0,)
        ref=f.finite.common.ref
        src=ref.adapter()
        need("if not a.cpu:" in src,'Cycles CPU selector')
        ref.adapter=lambda:src.replace('if not a.cpu:',"c.device='CPU'\nif False:")
        z,b,c=f.finite.cycles(d,(2939,1040) if a.actions==['shrink'] else (2308,1416) if a.actions==['event'] else (1790,997))[0]
        log(a.actions[0],z[120,120],b[120,120],c[120,120])
        return
    if a.actions==['oracle']:
        # Recheck the ideal envelopes with the current power supply.
        # Match the 2x2 replay work order in every oracle kernel.
        import contour_ceiling
        run.build=lambda q:build(q,a.src)
        old=aperture_replay.install
        def mapped(d,extension):
            def change(edit):
                extension(edit)
                p=d/'finite.metal'
                def every(name,x,y):
                    need(name=='finite.metal','oracle file')
                    x=x.replace('kernel void replay(','(')
                    y=y.replace('kernel void replay(','(')
                    need(p.read_text().count(x)==6,'oracle layout '+x)
                    p.write_text(p.read_text().replace(x,y))
                layout(every)
            old(d,change)
        aperture_replay.install=mapped
        sys.argv=[sys.argv[0],'--scene',a.scene]
        return contour_ceiling.main(d)
    modes=a.modes.split()
    track,xy=setup(d,a.scene,modes,a.src)
    def ident(k):
        src=run.files(binary(d,k).parent) if k!='split' else run.files(d/'engine')
        return dict(build=comparison.fingerprint(src),scene=a.scene)
    rows={k:ident(k) for k in modes}
    if a.table and a.table.exists():
        with a.table.open() as h:
            for r in csv.DictReader(h):
                k=r.pop('mode')
                if k in modes:need(r['build']==rows[k]['build'] and r['scene']==a.scene,'build or scene drift')
                rows[k]=r
    for op in a.actions:
        if op=='smoke':
            for k in modes:
                q=run.invoke(binary(d,k),d/'sphere',k,1,0,d/('smoke'+k),[0])
                log('smoke',k,q[0].mean())
        elif op=='outlier':
            need(a.scene=='second' and a.direct,'targeted Kitchen direct only')
            old=f.finite.common.ref.adapter()
            need('if not a.cpu:' in old,'Cycles selector')
            f.finite.common.ref.adapter=lambda:old.replace('if not a.cpu:',"c.device='CPU'\nif False:")
            for pose,x,y in [(7,811,547),(5,3246,698)]:
                f.finite.ids=(pose,)
                z,b,c=f.finite.cycles(d,(x-120,y-120))[pose]
                log('outlier',pose,x,y,z[120,120],b[120,120],c[120,120])
            for k in modes:
                result=f.capture(d,k,track,[5,7])
                log('samples',k,f.sf.image(result[7])[547,811],f.sf.image(result[5])[698,3246])
        elif op=='time':
            for k,r in f.timing(d,modes,track).items():rows[k].update(r)
        elif op=='arcs':
            import moment_arc
            moment_arc.bench(d,a)
        elif op=='images':images(d,a,modes,track,xy,rows)
        elif op=='profile':profile(d,a,modes,rows)
        elif op=='audit':audit(d,a,modes,rows)
        else:raise ValueError(op)
        if a.table:table(a.table,rows)

def cached_build(command,*,check):
    # Replay and audit change runtime-loaded Metal text between variants.
    # Reuse only byte-identical native build inputs within this disposable
    # invocation. Do not touch the original engine or any timed executable.
    root=Path(command[1]).parent
    need(check and command==['sh',root/'build.sh'],'unexpected diagnostic build')
    inputs={k:v for k,v in run.files(root).items() if not k.endswith('.metal')}
    cache=root.parent/('host-'+comparison.fingerprint(inputs))
    if cache.exists():shutil.copy2(cache,root/'world')
    else:
        subprocess.run(command,check=True)
        shutil.copy2(root/'world',cache)

def prepare_variant(module,root,change=None):
    from types import SimpleNamespace
    before=module.subprocess
    module.subprocess=SimpleNamespace(run=cached_build)
    try:
        if change is None:module.instrument(root)
        else:module.install(root,change)
    finally:module.subprocess=before

def layout(edit):
    # Explicitly map each four consecutive SIMD lanes to a native 2x2.
    edit('finite.metal','kernel void replay(uint2 pos [[thread_position_in_grid]],',
         'kernel void replay(uint2 grid [[thread_position_in_grid]],uint lane [[thread_index_in_simdgroup]],uint subgroup [[simdgroup_index_in_threadgroup]],uint width [[threads_per_simdgroup]],')
    edit('finite.metal','    uint i=pos.y*1920+pos.x;',"""    uint j=subgroup*width+lane,q=j/4;
    uint2 pos=(grid/uint2(16,8))*uint2(16,8)+2*uint2(q%8,q/8)+uint2(j&1,(j>>1)&1);
    uint i=pos.y*1920+pos.x;""")
def profile(d,a,modes,rows):
    import json,re
    fs=run.load(d/'sphere/frames.json')
    track=d/'poses.json'
    track.write_text(json.dumps([fs[j] for j in (0,0,6,6,0)]))
    for k in modes:
        root=d/('profile'+k)
        shutil.copytree(binary(d,k).parent,root)
        def change(replace):
            domain_law.replay(replace)
            layout(replace)
            if k[0] in 'PUVQHFDW':
                replace('finite.metal','g.record[3]=float4(plane,0);',
                        'g.record[3]=float4(plane,float(quad_ballot(g.liveMoment).all()));')
                replace('finite.metal','    if(s[0].w!=0)for','    g.liveMoment=s[3].w>0;\n    if(s[0].w!=0)for')
        prepare_variant(aperture_replay,root,change)
        cmd=[root/'world',*flags(k).split(),'--scene',d/'sphere/scene.json','--frames',track,
             '--count','5','--out',d/('p'+k)]
        out=subprocess.check_output(cmd,text=True)
        check=np.array(re.findall(r'^replay 0 \S+ (\S+) (\S+)',out,re.M),float)
        need(check.shape==(5,2) and np.isfinite(check).all() and (check[:,0]>0).all(),'missing replay')
        if k=='S64':log('replay population and radiance',check[1:3])
        if k[0] in f.domain_ids:
            again=np.array(re.findall(r'^replay 1 \S+ (\S+) (\S+)',out,re.M),float)
            log('rebuild max population and red-sum drift',k,np.max(np.abs(again-check),0))
        def mean(pattern):
            values=np.array(re.findall(pattern,out,re.M),dtype=float)
            if not len(values):return None
            need(len(values)==5 and np.isfinite(values).all(),'profile count')
            return np.round([values[1:].mean(),values[1:].min(),values[1:].max()],5).tolist()
        for label,pattern in [('bind',r'^bind (\S+)'),('cells',r'^cells (\S+)'),('ready',r'^replay 0 (\S+)'),('rebuilt',r'^replay 1 (\S+)')]:
            values=mean(pattern)
            if values is not None:
                rows[k].update(zip([label,label+'Min',label+'Max'],values))
                log('profile',k,label,values)
        need('ready' in rows[k] and ('rebuilt' in rows[k])==(k[0] in f.domain_ids),'profile coverage')
        if a.table:table(a.table,rows)
def instrument(d,k):
    prepare_variant(f.domain_counts,d)
    inc=lambda p,i:f'atomic_fetch_add_explicit({p}+{i},1u,memory_order_relaxed);'
    def sub(file,x,y):edit(d,file,x,y)
    sub('world.metal','counts+uint(h.clip.x)+3840*uint(h.clip.y)','counts+40*((uint(h.clip.x)+3840*uint(h.clip.y))&65535u)')
    # Isolate actual reflected source work. For paired packets transmission
    # and rough-sample branching are absent. Count launches and landings.
    mark='        Landing s=land(scene,p+N*.0003f,w,vertices,indices,starts,batches,a);'
    sub('world.metal',mark,mark+'\n#ifdef BEAM_SIDE\n'+inc('beams.count',18)+'if(s.hit)'+inc('beams.count',19)+'\n#endif')
    mark='            L+=sphereResponse(scene,beams,a.features.w>0,i,'
    sub('world.metal',mark,'            BeamReader counted=beams;if(onward)counted.count+=20;\n'+mark.replace('scene,beams,','scene,counted,'))
    mark='        printf("actual_queries=%llu\\n",total);'
    sub('world.mm',mark,mark+'''
        for(int n=0;n<40;n++){
            total=0;
            for(int j=0;j<65536;j++)total+=qc[j*40+n];
            printf("response%d=%llu\\n",n,total);
        }''')
    mark='        float3 H=normalize(V+w);'
    sub('finite.metal',mark,inc('g.count',1)+mark)
    mark='    float3 H=normalize(a.V+w);'
    sub('source.metal',mark,inc('a.count',1)+mark)
    mark='    bool inside=d2<=r2;'
    sub('finite.metal',mark,inc('g.count',2)+mark)
    mark='inline bool bandClear(instance_acceleration_structure scene,'
    sub('domain.metal',mark,mark+'device atomic_uint *counter,')
    p=d/'domain.metal'
    p.write_text(p.read_text().replace('bandClear(scene,a.origin,','bandClear(scene,a.count,a.origin,'))
    sub('domain.metal','    return pick.intersect(ray(origin,seg/len,',inc('counter',0)+'return pick.intersect(ray(origin,seg/len,')
    if k[0]=='B':
        mark='    float3 moment=0;'
        src=(d/'source.metal').read_text()
        fn=src[src.index('inline float3 sourceBRDF('):src.index('inline float3 sourceSegment(')]
        inspect=fn.replace('sourceBRDF','uncountedBRDF').replace(inc('a.count',1),'')+(here/'moment_audit.metal').read_text()
        sub('domain.metal','inline bool coefficientBound(',inspect+'\ninline bool coefficientBound(')
        sub('domain.metal',mark,inc('a.count',3)+inc('a.count',4)+'uint2 bits=0;'+mark)
        sub('domain.metal','        moment+=w;', '        bits[j>>5]|=1u<<(j&31);moment+=w;')
        sub('domain.metal','    if(projected<=0)return 0;\n    float3 w=normalize(moment);','    if(projected<=0){checkMoment(scene,a,bits,float3(0));return 0;}\n    float3 w=normalize(moment);')
        sub('domain.metal','    return sourceBRDF(a,w)*(projected/(float(EMITTER_COUNT)*dot(a.N,w)));','    float3 ans=sourceBRDF(a,w)*(projected/(float(EMITTER_COUNT)*dot(a.N,w)));checkMoment(scene,a,bits,ans);return ans;')
    if k[0] in 'AEW':
        mark='if(arcEligible(a,radius,shape))return arcResponse'
        sub('domain.metal',mark,'if(arcEligible(a,radius,shape))'+inc('a.count',15)+'\n    '+mark)
    if k[0] in 'PUVQHFDW':
        mark='            auto hit=q.intersect('
        sub('source.metal',mark,inc('a.count',0)+mark)
        src=(d/'source.metal').read_text()
        fn=src[src.index('inline float3 sourceBRDF('):src.index('inline float3 sourceSegment(')]
        inspect=fn.replace('sourceBRDF','uncountedBRDF').replace(inc('a.count',1),'')+(here/'moment_audit.metal').read_text()
        mark='inline float3 momentValue('
        sub('source.metal',mark,inspect+'\n'+mark)
        mark='    float4 moment=0;'
        if k[0] in 'FD':
            s='    uint2 bits=0;if(share){'+inc('a.count',3)+'}'
            sub('source.metal',mark,s+mark)
            mark='        if(!share||REPAIR)'
            sub('source.metal',mark,'bits[j>>5]|=1u<<(j&31);'+mark)
            mark='    return momentValue(a,moment/float(EMITTER_COUNT));'
            sub('source.metal',mark,inc('a.count',4)+'float3 ans=momentValue(a,moment/float(EMITTER_COUNT));checkMoment(scene,a,quad_sum(bits),ans);return ans;')
        else:
            sub('source.metal',mark,inc('a.count',3)+mark)
            mark='        float h=t.x*a.cap;'
            sub('source.metal',mark,'bits[j>>5]|=1u<<(j&31);'+mark)
            sub('source.metal','    return true;\n}',inc('a.count',4)+'checkMoment(scene,a,'+('bits' if k[0] in 'PU' else 'quad_sum(bits)')+',value);return true;\n}')
        if k[0]!='P':
            # Check that accepted reuse really has four contributing lanes.
            mark=inc('a.count',4)
            sub('source.metal',mark,mark+'if(quad_sum(1u)!=4u)'+inc('a.count',16))
    cached_build(['sh',d/'build.sh'],check=True)
def audit(d,a,modes,rows):
    import re
    for k in modes:
        root=d/('audit'+k)
        shutil.copytree(binary(d,k).parent,root)
        instrument(root,k)
        out=subprocess.check_output([root/'world',*flags(k).split(),'--scene',d/'sphere/scene.json',
           '--frames',d/'track.json','--count','2','--out',d/('check'+k)],text=True)
        v=np.array(re.findall(r'^response\d+=(\d+)',out,re.M),dtype='i8').reshape(2,40)
        rows[k].update(zip(('reflectionLaunch','reflectionHit','secondaryRays','secondaryMaterial','secondaryEligible'),v.mean(0)[18:23]))
        if directOnly or a.scene=='town':need(not v[:,18:].any(),'unexpected secondary')
        v=v[:,:18]+v[:,20:38]
        log('audit',k,v.mean(0))
        rows[k].update(rays0=int(v[0,0]),rays1=int(v[1,0]),**dict(zip(
            ('material','eligible','attempt','accepted'),v.mean(0)[1:5])))
        rows[k].update(zip(('checked','open','missed','added','lost','invented','material1','material10',
                            'total1','total10','arcCalls','incomplete','material2'),v.sum(0)[5:]))
        if a.table:table(a.table,rows)

def plate(path,names,images,xy,box,title):
    from domain_frontier import Image,ImageDraw
    x,y=xy;u,v=box
    im=Image.new('RGB',(1072,642),'#112132')
    pen=ImageDraw.Draw(im)
    def label(x,y,s,size=18,ink='#eff8ff'):
        pen.text((x,y),s,font=f.sf.font(size),fill=ink)
    label(20,13,f'{title}    /    changed contribution at ({x}, {y})',24)
    label(20,50,'Native 4K crop at normal exposure above. The same 40 × 40 pixels appear 6× larger below. No brightness gain.',17)
    for i,(name,a) in enumerate(zip(names,images)):
        h=20+264*i
        label(h,83,name)
        src=Image.fromarray(a.astype('u1'))
        im.paste(src,(h,114))
        px,py=x-u,y-v
        sx,sy=int(np.clip(px-20,0,200)),int(np.clip(py-20,0,200))
        im.paste(src.crop((sx,sy,sx+40,sy+40)).resize((240,240),Image.Resampling.NEAREST),(h,370))
        for a,b in [(h+6*(px-sx)+3,367),(h-3,370+6*(py-sy)+3)]:
            pen.ellipse((a-2,b-2,a+2,b+2),'#ffc56d')
        label(h,618,'RGB   '+'   '.join(map(str,np.asarray(src)[py,px])),16,'#ffc56d')
    im.save(path)

def images(d,args,modes,track,xy,rows):
    sites=(dict(contact=(31,1668,1242,False),edge=(0,1194,1357,True),opening=(31,3354,1983,False))
           if args.scene=='town' else
           dict(contact=(5,680,549,True),edge=(1,638,531,True),opening=(0,2415,1440,False),
                change=(6,2357,1012,False),neighbor=(6,2360,1014,False),event=(0,2428,1536,False),transfer=(0,1910,1117,False)))
    def extra(d,track,poses,stores):
        # Replay all intervening frames for stateful companions.
        def companion(source,direct,keys):
            root=d/('companionDirect' if direct else 'companionLegacy');root.mkdir()
            build(root/'engine',source)
            sha=comparison.fingerprint(run.files(root/'engine'))
            log('companion',sha,'direct',direct)
            for k in keys:
                run.MODES[k]=flags(k.upper())+(' --no-reflect --no-glass' if direct and not args.direct else '')
                out=d/('companion'+k)
                keep=[track.index(i) for i in poses]
                files=run.invoke(root/'engine/world',d/'sphere',k,len(track),0,out,keep,frames=d/'track.json',paths_only=True)
                stores[k]={i:files[track.index(i)].read_bytes() for i in poses}
                rows[k]=dict(scene=args.scene,build=sha,power='separate')
                shutil.rmtree(out)
        if args.persistent:companion(args.persistent,args.direct,['J16','K16','L16'])
        if args.direct_persistent and args.scene=='town':
            companion(args.direct_persistent,True,['j16','k16','l16','s16','n16'])
            for k in ('s16','n16'):
                log('Town matched features',k,[i for i in poses if not np.array_equal(f.sf.image(stores[k.upper()][i]),f.sf.image(stores[k][i]))])
        held.update(stores)
        # On repeat acquisition replace these complete-image differences.
        for r in rows.values():
            for key in ['changed32','peakChange']:r.pop(key,None)
        # Keep only the high-change position for a subsequent independent
        # crop. Select by the largest joint-vs-prior 64-site channel change,
        # without consulting the physical result.
        peak=arc=(-1,0,0,0)
        for i in poses:
            base=f.sf.image(stores['N64'][i])
            cold=f.sf.image(stores['J16'][i]) if args.persistent else None
            for k in list(stores):
                if k in ('N64','N16'):continue
                other=f.sf.image(stores[k][i])
                ref=f.sf.image(stores['j16'][i]) if k[0] in 'kl' else cold if k[0] in 'KL' else base if k.endswith('64') else f.sf.image(stores['N16'][i])
                delta=np.max(np.abs(other-ref),axis=2)
                y,x=np.unravel_index(delta.argmax(),delta.shape)
                rows[k]['changed32']=int(rows[k].get('changed32') or 0)+int((delta>32).sum())
                rows[k]['peakChange']=max(int(rows[k].get('peakChange') or 0),int(delta[y,x]))
                if k=='A64':arc=max(arc,(int(delta[y,x]),i,int(x),int(y)))
                log('change',k,i,int((delta>0).sum()),int((delta>32).sum()),int(delta[y,x]),x,y)
                if k=='Q64':peak=max(peak,(int(delta[y,x]),i,int(x),int(y)))
        extrema.update(arc=arc,pooled=peak)
        log('selected arc peak',arc)
        magnitude,t,px,py=arc
        if magnitude>0:
            bx,by=int(np.clip(px-120,2,3598)),int(np.clip(py-120,2,1918))
            f.finite.ids=(t,)
            z,b,c=f.finite.cycles(d,(bx,by))[t]
            ij=py-by,px-bx
            for k in ('S64','N64','A64','E64'):
                q=f.sf.image(stores[k][t])[by:by+240,bx:bx+240]
                log('arc site',k,q[ij],np.mean(np.square(q-z))**.5)
            log('arc physical',z[ij],.5*(b[ij].astype(float)-c[ij]))
        log('selected peak',peak)
        v,i,x,y=peak
        if args.plate:
            u,w=int(np.clip(x-120,2,3598)),int(np.clip(y-120,2,1918))
            f.finite.ids=(i,)
            z,aa,bb=f.finite.cycles(d,(u,w))[i]
            noise=.5*(aa.astype(float)-bb)
            names=['S64','N64','V64','Q64','H64']
            crops=[]
            for k in names:
                q=f.sf.image(stores[k][i])[w:w+240,u:u+240]
                log('crop',k,q[y-w,x-u],np.mean(np.square(q-z))**.5)
                crops.append(q)
            log('physical',z[y-w,x-u],noise[y-w,x-u],np.mean(noise*noise)**.5)
            title=('Town' if args.scene=='town' else 'Kitchen direct' if args.direct else 'Kitchen with metal')+f'   /   pose {i}'
            plate(args.plate,['36 baseline','Pooled rays','Joint','Cycles 512'],[crops[1],crops[2],crops[3],z],(x,y),(u,w),title)
    # Supplemental diagnostics use the existing reference draws. None
    # affects the registered gate. Keep only one scalar pair per route.
    held={};extrema={};warm={}
    cycles=f.finite.cycles
    def observe(d,box=None):
        q=cycles(d,box)
        if box==xy and tuple(q)==(5,6):warm.update(q)
        return q
    f.finite.cycles=observe
    try:scores=f.images(d,modes,track,xy,None,None,hard_sites=sites,extra_captures=extra)
    finally:f.finite.cycles=cycles
    x,y=xy
    ref=np.stack([warm[i][0] for i in (5,6)]).astype(float)
    for k,frames in held.items():
        pair=np.stack([f.sf.image(frames[i])[y:y+240,x:x+240] for i in (5,6)])
        rows[k].update(zip(('warmSSIMLoss','warmSSIMLoss99'),np.round(f.sf.structural(pair,ref),8)))
    for key,(_,i,x,y) in extrema.items():
        a,b,z=[f.sf.image(d/f'dense-{j}-{i}.png')[y,x] for j in range(3)]
        log('dense site',key,i,x,y,z,(a-b)*.5)
        log('selected RGB',key,{k:f.sf.image(v[i])[y,x].astype(int).tolist() for k,v in held.items() if k.endswith('64')})
    rows['split']=dict(scene=args.scene,build=rows['N64']['build'])
    for k,r in scores.items():rows[k].update(r)
    table(args.table,rows)
    if args.sensitivity:
        need(args.scene=='second','Kitchen sensitivity only')
        domain_confirm.score(d,{k:dict(r,mode=k) for k,r in rows.items()},track,args.sensitivity,held)
if __name__=='__main__':sys.exit(scratch.managed(main))
