"""Physical receiver charts. Every stage runs against a disposable World build."""
import sys
sys.dont_write_bytecode=True
from finite import run,comparison,scratch,np,log,need,shutil,subprocess,argparse
import finite,domain_scene,domain_onward,domain_readers
import copy
def flags(m,n):
    if m==-1:
        return flags(0,n)+' --emitter-method 2 --emitter-seed 37 --emitter-coherent'
    return ('--camera-owner --hard-rays --ordered-landings --emitter-opaque --surface-bounce 4 --donor-sky'
            f' --emitter-samples {n}'+(' --emitter-aperture' if m else '')+
            (f' --emitter-method {m}' if m>1 else ''))

def build(d):
    run.build(d/'e')
    return d/'e/world'

def raw(d,e,m,n,name,start=0,count=1,frames=None):
    cmd=[e,'--scene',d/'sphere/scene.json','--out',d/name,'--start',str(start),'--count',str(count),*flags(m,n).split()]
    if frames:cmd+=['--frames',frames]
    out=subprocess.check_output(cmd,text=True)
    for row in out.splitlines():
        if row.startswith(('domain_compile','occupied','readers','reuse','expanded')):log(m,name,row)
        if row.startswith('contact '):contact(d,start,row)
    shutil.rmtree(d/name)
    return out

def contact(d,i,row,edges=False):
    # Double precision, independently intersect every translated source
    # triangle with the actual FP32 ray given to hardware.
    p=d/'sphere';s=run.load(p/'scene.json');f=run.load(p/'frames.json')[i]
    v=np.fromfile(p/s['vertices'],'f4').reshape(-1,8)[:,:3].astype('f8')
    ix=np.fromfile(p/s['indices'],'u4')
    data=np.array(row.split()[1:],dtype='u4')
    o,w,limit=np.split(data[6:].view('f4').astype('f8'),[3,6])
    hits=[]
    for b in s['draws']:
        shift=np.array(f['offsets'][b['object']],dtype='f4')
        a,x,y=(v[ix[b['first']:b['first']+b['count']]].reshape(-1,3,3)+shift).transpose(1,0,2)
        u=x-a;t=y-a;h=np.cross(w,t);g=o-a;q=np.cross(g,u)
        dot=lambda a,b:np.sum(a*b,axis=1)
        with np.errstate(divide='ignore',invalid='ignore'):
            den=dot(u,h);r=dot(g,h)/den;j=dot(q,w)/den;z=dot(q,t)/den
            eps=np.minimum(np.minimum(r,j),1-r-j)
        for k in np.nonzero((z>=.0002)&(z<=limit)&(eps>=-1e-4))[0]:
            hits.append((float(z[k]),b['name'],b['first']//3+int(k),float(eps[k])))
            if edges:
                points=v[ix[b['first']+3*k:b['first']+3*k+3]]
                h=int(np.argmin([1-r[k]-j[k],r[k],j[k]]))
                A,B=points[(h+1)%3],points[(h+2)%3]
                X=o-shift
                n=np.cross(A-X,B-A)
                sign=np.sign(n@(points[h]-X))
                # Illustrate cancellation, no Metal contraction emulation.
                a32=A.astype('f4')-X.astype('f4')
                b32=B.astype('f4')-X.astype('f4')
                old=np.cross(a32,b32)
                stable=np.cross(a32,(B-A).astype('f4'))
                log('signed micro-radians exact / old / local edge',1e6*sign*np.array([n,old,stable])@w/np.linalg.norm([n,old,stable],axis=1))
    log('contact pose',i,data[:6].tolist(),data[6:].tolist(),sorted(hits)[:5])
def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('steps',nargs='+',choices=['audit','smoke','spread','timing','stages','images','edits','laws','difference'])
    p.add_argument('--town',action='store_true')
    p.add_argument('--modes',type=int,nargs='+',default=[0,23,40,41])
    p.add_argument('--sites',type=int,default=4)
    p.add_argument('--extra-sites',type=int,nargs='+',default=[])
    p.add_argument('--states',type=int,default=8)
    p.add_argument('--spiral-match',type=int)
    o=p.parse_args()
    need(1<=o.states<=8,'use a prefix of the eight moving states')
    need(not o.town or not {'edits','laws','images'}.intersection(o.steps),'Kitchen-only stage')
    need(not {'edits','laws'}.issubset(o.steps),'run edits and laws in separate invocations')
    need('difference' not in o.steps or {41,43}.issubset(o.modes),'compare 41 and 43 together')
    need(o.sites<=64 or 'audit' not in o.steps,'32-bit counters can overflow above 64')
    (finite if o.town else domain_scene).prepare(d)
    e=build(d)
    log('engine',comparison.fingerprint(run.files(e.parent)),'input',comparison.fingerprint(run.inputs(d/'sphere')))
    for m in o.modes:run.MODES[str(m)]=flags(m,o.sites)
    if 'spread' in o.steps:
        # Counter the concentration of area on a few large sheets by using
        # characteristic length as the allocation weight. Keep total slots.
        header=e.parent/'occupied.h'
        t=header.read_text()
        for a,b in [('f.area*mid','sqrt(f.area)*mid'),('f.area*lo','sqrt(f.area)*lo'),
                    ('2.*bank/std::min_element(faces.begin(),faces.end(),cmp)->area',
                     '2.*bank/sqrt(std::min_element(faces.begin(),faces.end(),cmp)->area)')]:
            need(t.count(a)==1,'allocation anchor '+a)
            t=t.replace(a,b)
        header.write_text(t)
        subprocess.run(['sh',e.parent/'build.sh'],check=True)
        o.steps.remove('spread')
    for s in o.steps:
        if s=='smoke':
            for m in o.modes:raw(d,e,m,o.sites,f't{m}')
        else:globals()[s](d,e,o)

def timing(d,e,o):
    stats={m:[] for m in o.modes}
    for seq in (o.modes,o.modes[::-1]):
        for m in seq:
            dest=d/f't{m}'
            c={}
            q=run.invoke(e,d/'sphere',str(m),o.states,0,dest,counters=c)
            rows=run.read(dest/'frames.csv')
            dt=np.diff([float(rows[0]['begin_us'])]+[float(r['done_us']) for r in rows])/1000
            stats[m].append((dt,[q[k] for k in ('gpu','update','launch_first','metal','rss')]+[c.get('domain_compile_us',0)*.001]))
            log('clock',m,q['mean'],q['device'],[s.splitlines()[0] for s in q['power']])
            shutil.rmtree(dest)
    for m,both in stats.items():
        dt=np.concatenate([x for x,_ in both]);a=np.array([v for _,v in both])
        log('mean fps p50 p95 p99 gpu update launch metal rss compile',m,*np.round(
            [dt.mean(),1000/dt.mean(),*np.percentile(dt,[50,95,99]),*a[:,:3].mean(0),*(a[:,3:5].max(0)/1e6),a[:,5].mean()],3))

def stages(d,e,o):
    for n in [o.sites,*o.extra_sites]:
        for m in o.modes:
            run.MODES[str(m)]=flags(m,n)
            dest=d/'split'
            v=[]
            q=finite.common.split(e,d/'sphere',None,str(m),o.states,dest,v)
            log('split',n,m,'coverage+laws',np.mean(v[1:]),q)
            shutil.rmtree(dest)

def difference(d,e,o):
    f=run.load(d/'sphere/frames.json')
    frames=d/'pair.json'
    run.put(frames,[f[0],f[1],f[6]])
    def get(binary,tag):
        return np.stack(list(run.invoke(binary,d/'sphere',tag,3,0,d/tag,[0,1,2],frames=frames).values()))
    q=get(e,'43').astype('i2')-get(e,'41')
    y,x=domain_scene.crop
    log('0-1 full and crop RGB difference',run.pair_rms(q[:2]),run.pair_rms(q[:2,y:y+240,x:x+240]))
    log('fixed-original RGB RMS by pose',*[run.rms(x) for x in q],
        'peak',int(abs(q).max()),'changed pixels',int(np.any(q!=0,axis=-1).sum()),
        'over 32',int(np.any(abs(q)>32,axis=-1).sum()))

def images(d,e,o):
    need(not o.town,'Kitchen references only')
    domain_onward.cycles(d,False,False)
    domain_onward.cycles(d,domain_scene.crop,False)
    y,x=domain_scene.crop
    ref=np.load(d/'full.npy')[:,0].astype('f4');crop=np.load(d/'crop.npy')[:,0].astype('f4')
    for n in [o.sites,*o.extra_sites,*([o.spiral_match] if o.spiral_match else [])]:
        log('sphere sites',n)
        for m in (o.modes[:1] if n==o.spiral_match else o.modes):
            run.MODES[str(m)]=flags(m,n)
            dest=d/f'i{m}'
            c=np.stack(list(run.invoke(e,d/'sphere',str(m),2,0,dest,[0,1]).values()))
            if m==o.modes[0]:baseline=c.astype('i2')
            diff=c-baseline
            log('images',m,run.pair_rms(c-ref),run.pair_rms(c[:,y:y+240,x:x+240]-crop),
                'vs first',run.pair_rms(diff),'peak',int(abs(diff).max()),'over 32',int((np.max(abs(diff),axis=-1)>32).sum()),
                'worst 120 tile spatial, change',run.worst(run.tile(c-ref)),run.worst(run.tile(np.diff(c-ref,axis=0))))
            shutil.rmtree(dest)

# Instrument the real readers after horizons. Replay only the decisions whose
# binary outcome the compiler supplied. Compare equivalent original rays.
AUDIT=r"""
    uint bucket=g.reader;
    if(bucket){
        float3 rEye=g.eye-a.origin;
        float lenEye=length(rEye);
        bucket=1;
        if(!g.screen)bucket=3;
        else if(lenEye>.0006f){
            intersector<triangle_data,instancing> eyeTest;
            eyeTest.assume_geometry_type(geometry_type::triangle);
            eyeTest.force_opacity(forced_opacity::opaque);
            eyeTest.accept_any_intersection(true);
            if(eyeTest.intersect(ray(a.origin,rEye/lenEye,.0002f,lenEye-.0004f),scene,255).type!=intersection_type::none)bucket=2;
        }
    }
    device atomic_uint *cnt=g.counts+bucket*10;
    atomic_fetch_add_explicit(cnt+shape,1,memory_order_relaxed);
    if(g.domainId)atomic_fetch_add_explicit(cnt+4,1,memory_order_relaxed);
    uint eligible=0,omitted=0,wrong=0,witness=0;
    for(uint j=0;j<EMITTER_COUNT;j++){
        float3 rule=emitterRule[j],w;
        float3 seg=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
        if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)continue;
        float len=length(seg);if(!(len>.0006f))continue;
        eligible++;
        // Regression sites
        bool dark=shape==3||((shape==2||(!shape&&SOURCE_METHOD>=24&&m.size))&&domainDark(m,seg));
        if(!shape&&!dark)continue;
#ifdef STABLE_EDGE
        bool uncertain=sampleSupport(shape,m,seg)==0;
        if(uncertain)atomic_fetch_add_explicit(g.counts+900,1,memory_order_relaxed);
        else
#endif
        omitted++;
        intersector<triangle_data,instancing> probe;
        probe.assume_geometry_type(geometry_type::triangle);
        probe.force_opacity(forced_opacity::opaque);
        probe.accept_any_intersection(true);
        ray trial(a.origin,seg/len,.0002f,len-.0004f);
        if(dark!=(probe.intersect(trial,scene,255).type!=intersection_type::none)){
#ifdef STABLE_EDGE
            if(uncertain){atomic_fetch_add_explicit(g.counts+901,1,memory_order_relaxed);continue;}
#endif
            wrong++;
            uint id=atomic_fetch_add_explicit(g.counts+52,1,memory_order_relaxed);
            if(id<64){
                device uint *r=reinterpret_cast<device uint *>(g.counts+53+13*id);
                r[0]=bucket;r[1]=light;r[2]=j;r[3]=g.domainId;r[4]=shape;r[5]=uint(dark);
                for(uint k=0;k<3;k++){r[6+k]=as_type<uint>(float(trial.origin[k]));r[9+k]=as_type<uint>(float(trial.direction[k]));}
                r[12]=as_type<uint>(len-.0004f);
            }
        }
    }
    atomic_fetch_add_explicit(cnt+5,eligible,memory_order_relaxed);
    atomic_fetch_add_explicit(cnt+6,omitted,memory_order_relaxed);
    atomic_fetch_add_explicit(cnt+7,wrong,memory_order_relaxed);
    // Count active readers sharing a SIMD execution group with at least
    // one remaining hardware query. This is a divergence diagnostic only.
    uint anyRay=simd_any(eligible>omitted);
    uint allRay=simd_all(eligible>omitted);
    atomic_fetch_add_explicit(g.counts+40+bucket,eligible>omitted,memory_order_relaxed);
    atomic_fetch_add_explicit(g.counts+44+bucket,anyRay,memory_order_relaxed);
    atomic_fetch_add_explicit(g.counts+48+bucket,allRay,memory_order_relaxed);
"""
def instrument(d,e,stats):
    b=d/('inspect' if stats else 'edits')
    shutil.copytree(e.parent,b)
    def edit(file,key,replace):
        p=b/file;s=p.read_text()
        need(s.count(key)==1,'anchor changed '+key)
        p.write_text(s.replace(key,replace))
    if stats:
        from occupied_contacts import contacts
        match=[]
        for k,(_,(_,light,j,cell,_,_),r) in enumerate(contacts):
            xyz=','.join(str(x)+'u' for x in r[:3])
            match.append(f'''if(j=={j}&&light=={light}&&g.domainId=={cell}&&all(as_type<uint3>(a.origin)==uint3({xyz}))){{
                atomic_fetch_add_explicit(g.counts+906+{k},1,memory_order_relaxed);witness++;
                #ifdef STABLE_EDGE
                if(!sampleSupport(shape,m,seg))atomic_fetch_add_explicit(g.counts+912+{k},1,memory_order_relaxed);
                #endif
            }}''')
        edit('world.metal','inline void surfaceSample(',domain_readers.project+'inline void surfaceSample(')
        for key,t in [('sum.rgb+=t.em+pointResponse','t'),('return s.em+s.rho*','s')]:
            edit('world.metal',key,f'beams.reader=1;beams.screen=screenCell({t}.p,a);'+key)
        edit('beams.metal','uint domainId;','uint domainId,reader,screen;float3 eye;device atomic_uint *counts;')
        edit('world.metal','fragment float4 shade(GradIn h [[stage_in]],','fragment float4 shade(GradIn h [[stage_in]], device atomic_uint *counts [[buffer(20)]],')
        edit('world.metal','beams.domainId=1+', 'beams.counts=counts;beams.eye=a.eye.xyz;beams.reader=0;beams.domainId=1+')
        edit('domain.metal','// Instrumentation hook.',AUDIT.replace('// Regression sites','#ifdef STABLE_EDGE\n'+'\n'.join(match)+'\n#endif'))
        edit('domain.metal','float3 sum=0;\n    #pragma clang loop unroll(disable)','uint traced=0;float3 sum=0;\n    #pragma clang loop unroll(disable)')
        edit('domain.metal','if(len>.0006f){','if(len>.0006f){traced++;')
        edit('domain.metal','return sum/float(EMITTER_COUNT);','atomic_fetch_add_explicit(g.counts+902+bucket,traced,memory_order_relaxed);return sum/float(EMITTER_COUNT);')
        edit('domain.metal','float3 w=normalize(moment);','if(witness)atomic_fetch_add_explicit(g.counts+918,witness,memory_order_relaxed);atomic_fetch_add_explicit(cnt+8+uint(shape==2),1,memory_order_relaxed);float3 w=normalize(moment);')
        edit('world.mm','    bool needsDepth() const','    id<MTLBuffer> counts;\n    bool needsDepth() const')
        edit('world.mm','            [enc setFragmentBuffer:beams.atlas','            [enc setFragmentBuffer:counts offset:0 atIndex:20];\n            [enc setFragmentBuffer:beams.atlas')
        edit('world.mm','        auto cb=engine.encode(','        if(!engine.counts)engine.counts=[engine.dev newBufferWithLength:4096 options:MTLResourceStorageModeShared]; memset(engine.counts.contents,0,4096);\n        auto cb=engine.encode(')
        edit('world.mm','        engine.beams.collect();','''        engine.beams.collect();
            printf("readers");for(int k=0;k<52;k++)printf(" %u",((uint32_t*)engine.counts.contents)[k]);puts("");
            auto raw=(uint32_t*)engine.counts.contents;
            printf("expanded uncertain flagged errors caught and actual hardware by bucket");for(int i=900;i<906;i++)printf(" %u",raw[i]);puts("");
            printf("expanded witnessed / fallback / moment");for(int i=906;i<=918;i++)printf(" %u",raw[i]);puts("");
            for(unsigned i=0;i<raw[52]&&i<64;i++){printf("contact");for(int j=0;j<13;j++)printf(" %u",raw[53+13*i+j]);puts("");}''')
    else:
        edit('domain_tile.metal','if(stillValid(b,tid,box,B,l,h,pad))return;', 'cell.reserved.x=0;if(stillValid(b,tid,box,B,l,h,pad)){cell.reserved.x=1;return;}')
        edit('world.mm','        engine.beams.collect();','''        engine.beams.collect();
            auto &dom=engine.beams.domain;
            auto b=(uint32_t*)engine.beams.atlas.contents;
            auto cells=b+4*(b[0]+2*dom.slots());
            unsigned active=0,reused=0;
            static std::vector<std::vector<unsigned>> codes(7);
            std::vector<unsigned> current;
            uint64_t hash=14695981039346656037ull;
            auto mix=[&](unsigned v){hash=(hash^v)*1099511628211ull;};
            for(int l=0;l<engine.a.lightCount;l++)for(unsigned i=dom.firstPhysical();i<dom.slots();i++){
                if(!b[4*(b[0]+2*i)+3])continue;
                active++;reused+=cells[48*(l*dom.slots()+i)+4];
                auto box=b+4*(b[0]+2*i);
                for(int k=0;k<3;k++){mix(box[k]);mix(box[k+4]);}
                auto c=cells+48*(l*dom.slots()+i);
                current.push_back(c[0]);
                mix(c[0]);
                if(c[0]<=10)for(unsigned k=0;k<c[0]*4;k++)mix(c[8+k]);
            }
            if(index<7)codes[index]=current;
            else if(index<=20&&index%2==0){
                auto &prior=codes[(index-8)/2];
                std::map<std::pair<unsigned,unsigned>,unsigned> diff;
                for(size_t i=0;i<current.size()&&i<prior.size();i++)
                    if(current[i]!=prior[i])diff[{prior[i],current[i]}]++;
                for(auto &entry:diff)printf("expanded pose %d warm %u forced %u count %u\\n",
                                             (index-8)/2,entry.first.first,entry.first.second,entry.second);
            }
            printf("reuse %u %u %llu\\n",reused,active,(unsigned long long)hash);''')
    subprocess.run(['sh',b/'build.sh'],check=True)
    return b/'world'

def audit(d,e,o):
    v=instrument(d,e,True)
    for m in o.modes:
        if m>=23:
            for i in [0,6]:
                out=raw(d,v,m,o.sites,f'a{m}-{i}',i)
                if not o.town and m==43 and o.sites==64:
                    rows=out.splitlines()
                    counters=next(x.split()[1:] for x in rows if x.startswith('readers '))
                    need(not any(map(int,counters[7:40:10])),'sampled binary disagreement')
                    sites=next(x.split()[-13:] for x in rows if x.startswith('expanded witnessed '))
                    expected=([1]*3+[0]*3) if i==0 else ([0]*3+[1]*3)
                    need(list(map(int,sites))==expected*2+[0],'missed regression ray or bypassed guard')
def editSequence(d):
    f=run.load(d/'sphere/frames.json')
    # Change camera/material/intensity alone, one light, one group, then
    # discontinuously move a group through the room, cut and return home.
    a=copy.deepcopy(f[0]);a.update({k:f[1][k] for k in ('eye','forward','right','up','tint')})
    a['lights'][0]['power']=f[1]['lights'][0]['power']
    b=copy.deepcopy(a);b['lights'][0]=f[1]['lights'][0]
    c=copy.deepcopy(b);c['offsets'][-1]=f[4]['offsets'][-1]
    h=copy.deepcopy(c);h['offsets'][-1]=[1.2,-.3,1.7]
    return [f[0],a,b,c,h,f[6],f[0]]
def laws(d,e,o):
    v=instrument(d,e,False)
    seq=editSequence(d)
    forced=[]
    for f in seq:
        g=copy.deepcopy(f)
        for l in g['lights']:l['radius']+=1
        forced.extend([g,f])
    path=d/'edits.json';run.put(path,seq+forced)
    for m in o.modes:
        result=raw(d,v,m,o.sites,f'h{m}',count=len(seq+forced),frames=path)
        rows=[x.split() for x in result.splitlines() if x.startswith('reuse ')]
        rebuilt=rows[len(seq)+1::2]
        need(len(rebuilt)==len(seq) and all(x[1]=='0' for x in rebuilt),'expected full reconstruction')
        same=[x[-1]==y[-1] for x,y in zip(rows,rebuilt)]
        log('same physical law hash',same)
        if m==43:
            need(all(same),'incremental law disagrees with forced rebuild')
            n=len(seq)
            # Check all uninstrumented images too. Only retain the compared
            # poses briefly. Intervening edits force full reconstruction.
            ids=[*range(n),*range(n+1,3*n,2)]
            paths=run.invoke(e,d/'sphere',str(m),3*n,0,d/'stores',ids,frames=path,paths_only=True)
            for i in range(n):
                need(np.array_equal(run.rgb(paths[i]),run.rgb(paths[n+1+2*i])),'forced rebuild store changed')
            shutil.rmtree(d/'stores')
            log('all incremental stores matched forced rebuilds')
def edits(d,e,o):
    v=instrument(d,e,False)
    seq=editSequence(d)
    path=d/'edits.json';run.put(path,seq)
    for m in o.modes:
        if m<40:continue
        raw(d,v,m,o.sites,f'r{m}',count=len(seq),frames=path)
        warm=run.invoke(e,d/'sphere',str(m),len(seq),0,d/'warm',range(len(seq)),frames=path,paths_only=True)
        for i in range(len(seq)):
            if i in (0,len(seq)-1):continue
            cold=run.invoke(e,d/'sphere',str(m),1,i,d/'cold',[i],frames=path)[i]
            delta=cold.astype('i2')-run.rgb(warm[i])
            log('cold',m,i,int(abs(delta).max()),np.count_nonzero(delta))
            shutil.rmtree(d/'cold')
        log('return-home store equal',np.array_equal(run.rgb(warm[0]),run.rgb(warm[len(seq)-1])))
        shutil.rmtree(d/'warm')
if __name__=='__main__':sys.exit(scratch.managed(main))
