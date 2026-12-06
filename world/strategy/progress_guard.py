"""Replay nominal ambiguity, actual angular queries and radiometric consequences."""
import sys
sys.dont_write_bytecode=True
import argparse,csv,subprocess
from pathlib import Path
from types import SimpleNamespace
import progress as p,progress_audit as a,visibility_transfer as vt
from progress import np,run,M,log,need,scratch
here=Path(__file__).parent
extra=set()
def targets():
    # Original five observations plus new disputed sites from the first
    # detailed diagnostic. Keep every original case even if signs move.
    s={(10,2726,1388,1,55),(12,2352,2034,0,3),(14,2402,1911,0,13)}
    with (here/'progress_stress_audit.csv').open() as f:
        for r in csv.DictReader(f):
            if int(r.get('falseDark',0) or 0):
                s.add((int(r['mode'].split('-')[-1]),*[int(r['witness'+i]) for i in ('X','Y','Lamp','Site')]))
    return s|extra

def install(e,before_build=None):
    fields=a.instrument(e)
    need(len(fields)<=45,'counter range')
    def edit(f,x,y):M.edit(e,f,x,y)
    def after(f,x,y):edit(f,x,x+'\n'+y)
    edit('source.metal','bool inside; device atomic_uint *count;',
         'bool inside; device atomic_uint *count;device atomic_uint *logs;device float4 *detail;bool observe;uint pixel,lamp;')
    d='domain.metal'
    # Reuse the exact sweep to classify a chosen nominal azimuth. This
    # helper is diagnostic. The production reader selects different sites.
    source=(e/d).read_text()
    sweep=source[source.index('inline float2 splitArc('):source.index('    float x=bandDraw(')]
    sweep=sweep.replace('inline float2 splitArc','inline uint probeSweep')+'''
    uint j=0;while(j<n&&u>=cut[j])j++;
    return (unknown>>j)&1?0:((open>>j)&1?1:3);
}
'''
    mark='#include "policy.metal"'
    edit(d,mark,sweep+(here/'progress_guard.metal').read_text()+'\n'+mark)
    after(d,'    bool learned=owner.n!=11&&owner.reserved.x!=0;', '''
    a.logs=g.witness-63+64*65536;
    a.pixel=g.flatPixel;a.lamp=light;a.detail=nullptr;
    a.observe=learned&&shape==2;
''')
    chosen='||'.join(f'(a.pixel=={x+3840*y}u&&light=={l}&&j=={j})' for _,x,y,l,j in sorted(targets()))
    mark='            if(now==0||now==then)continue;'
    edit(d,mark,'''
            bool forced='''+chosen+''';
            if(forced||(now&&now!=then)){
                bool hw=bandClear(scene,a.origin,s);
                uint guarded=sampleSupport(shape,m,s);
                bool dispute=now&&now!=then&&((now==1)!=hw);
                if(guarded){
                    atomic_fetch_add_explicit(a.count+(guarded==3?58:59),1u,memory_order_relaxed);
                    if(dispute)atomic_fetch_add_explicit(a.count+60,1u,memory_order_relaxed);
                }
                if(forced||dispute){
                    if(a.detail)atomic_fetch_add_explicit(a.count+61,1u,memory_order_relaxed);
                    device float4 *v=guardRecord(a,m,s,j,dispute?2:1,hw,0.f);
                    if(v){
                        a.detail=v;
                        float q=rule.x*a.cap;
                        float t=a.dist*(1-q)-sqrt(max(0.f,a.r2-a.d2*q*(2-q)));
                        float phi=fract(atan2(rule.z,rule.y)*(.5f*invPi));
                        float3 u=0,z=0;
                        v[17]=float4(shape,prior,guarded,probeSweep(a,m,q,t,phi,u,z));
                        v[18]=float4(now,then,owner.n,owner.reserved.z);
                        v[21]=float4(sourceBRDF(a,w)/float(EMITTER_COUNT),0);
                        v[19]=float4(float(older),owner.reserved.y&0x7fffffffu,rule.x,t);
                    }
                }
            }
'''+mark)
    after(d,'                    weight=domainArc(a,m,q,t,u,w);','''                    if(weight>0)paidGuard(scene,a,m,t*w-.0003f*a.N,j,0,3,weight,w);''')
    edit(d,'if(masses.y>0&&bandClear(scene,a.origin,t*test-.0003f*a.N))',
         'if(masses.y>0&&paidGuard(scene,a,m,t*test-.0003f*a.N,j,1,2,masses.y,test))')
    path=e/d
    source=path.read_text().replace('if(sampleSupport(2,m,v)!=2&&!bandClear(scene,a.origin,v))weight=0;',
        'if(!paidGuard(scene,a,m,v,j,0,sampleSupport(2,m,v)==2?1:2,weight,w))weight=0;')
    path.write_text(source)
    edit(d,'    return sum/float(EMITTER_COUNT);','''    if(a.detail)a.detail[20]=float4(sum/float(EMITTER_COUNT),64);
    return sum/float(EMITTER_COUNT);''')
    f='policy.metal'
    edit(f,'if(sampleSupport(2,m,s)==2||bandClear(scene,a.origin,s))sum+=mass.x*sourceBRDF(a,w);',
         'if(paidGuard(scene,a,m,s,j,0,sampleSupport(2,m,s)==2?1:2,mass.x,w))sum+=mass.x*sourceBRDF(a,w);')
    edit(f,'if(mass.y>0&&bandClear(scene,a.origin,t*test-.0003f*a.N))sum+=mass.y*sourceBRDF(a,test);',
         'if(mass.y>0&&paidGuard(scene,a,m,t*test-.0003f*a.N,j,1,2,mass.y,test))sum+=mass.y*sourceBRDF(a,test);')
    edit(f,'    return sum/32;','    if(a.detail)a.detail[20]=float4(sum/32,32);\n    return sum/32;')
    after('world.mm','        printf("events");',r'''
        auto *w=qc+64*65536;
        check(w[0]<=256,@"detail overflow");
        if(w[0]){
            FILE *f=fopen(join(out,[NSString stringWithFormat:@"probe%d",index]).fileSystemRepresentation,"wb");
            check(f&&fwrite(w+4,432*16,w[0],f)==w[0]&&!fclose(f),@"detail export");
        }''')
    # Midpoints of the discarded dark intervals test the actual production
    # partition. They are verification probes only. Open samples are
    # checked at their precise consumed directions by paidGuard.
    edit(d,'inline float2 splitArc(SourceCap a,',"""inline bool bandClear(instance_acceleration_structure scene,float3 origin,float3 seg);
inline device float4 *guardRecord(SourceCap a,thread const DomainMask &m,float3 seg,uint j,
                                  uint route,bool actual,float weight);
inline float2 splitArc(instance_acceleration_structure scene,uint ring,SourceCap a,""")
    path=e/d
    s=path.read_text()
    marker='        start=cut[j];bits^=flip[j];'
    at=s.index(marker,s.index('inline float2 splitArc('))
    s=s[:at]+"""
        else if(a.observe&&len>0){
            float phi=(start+.5f*len)*2*M_PI_F;
            float3 v=t*(z*a.k+s*(cos(phi)*a.X+sin(phi)*a.Y))-.0003f*a.N;
            atomic_fetch_add_explicit(a.count+45,1u,memory_order_relaxed);
            if(bandClear(scene,a.origin,v)){
                atomic_fetch_add_explicit(a.count+46,1u,memory_order_relaxed);
                guardRecord(a,m,v,ring,14,true,len);
            }
        }
"""+s[at:]
    path.write_text(s)
    for name in (d,f):edit(name,'=splitArc(a,m,q,t,','=splitArc(scene,j,a,m,q,t,')
    if before_build:before_build(e)
    a.pa.build(e)
    return fields

def build_cpu(d):
    # Reuse the independent consumer's double BVH, with endpoints supplied
    # as directions and upper trim in double. Use the GPU's lower trim.
    src=(here/'visibility_consumer.cpp').read_text().split('enum Decision')[0]
    src=src.replace('double lo=.0002;','double lo=double(.0002f);').replace('d<.0002||','d<double(.0002f)||')
    src+=r'''
int main(){
    auto mesh=load<Triangle>("mesh");
    Tree b(mesh);
    auto rays=load<Ray>("rays");
    ofstream f("hits",ios::binary);
    for(auto ray:rays){
        Hit h;b.query<1>(ray,h);
        double values[]={double(h.id),h.t};
        f.write((char*)values,sizeof(values));
    }
}
'''
    (d/'ray.cpp').write_text(src)
    subprocess.run(['c++','-std=c++17','-O3','ray.cpp','-o','ray'],cwd=d,check=True)

def rays(o,w,t):
    return np.column_stack([np.broadcast_to(o,w.shape),w,np.asarray(t)+.0004])
def normalized(v):return v/np.linalg.norm(v,axis=1,keepdims=True)
def brdf(z,w):
    n=z[8,:3];eye=z[9,:3];plane=z[10,:3]
    h=normalized(eye+w)
    sat=lambda x:x.clip(0,1)
    nl=sat(w@n);nh=sat(h@n);vh=sat(h@eye)
    nv=z[6,3];aa=z[7,3];gv=z[8,3]
    D=aa/np.maximum((nh**2*(aa-1)+1)**2,1e-12)
    G=.5/np.maximum(nl*gv+nv*np.sqrt(nl**2*(1-aa)+aa),1e-7)
    F=z[12,:3]+(1-z[12,:3])*(1-vh[:,None])**5
    value=nl[:,None]*((1-F)*z[11,:3]+(D*G)[:,None]*F)
    value[(plane@eye)*(w@plane)<0]=0
    return value
def dense(z):
    # Two independent randomized shifts of a stratified equal-solid-angle
    # sphere cap sequence. A split is a noise diagnostic only.
    rng=np.random.default_rng(173)
    i=np.arange(32768)
    u,v=np.vstack([np.column_stack([(i+rng.random())/len(i),np.mod(.6180339887498949*i+rng.random(),1)]) for _ in range(2)]).T
    o=z[1,:3];d=z[4,:3];r2=z[4,3]
    k=d/np.linalg.norm(d)
    x=z[6,:3]
    x=x-x.dot(k)*k;x/=np.linalg.norm(x)
    y=np.cross(k,x)
    if y.dot(z[7,:3])<0:y=-y
    cap=1-np.sqrt(1-r2/d.dot(d))
    q=cap*u;s=np.sqrt(q*(2-q))
    phi=2*np.pi*v
    w=np.outer(1-q,k)+np.outer(s*np.cos(phi),x)+np.outer(s*np.sin(phi),y)
    t=np.linalg.norm(d)*(1-q)-np.sqrt(np.maximum(0,r2-d.dot(d)*s*s))
    seg=t[:,None]*w-.0003*z[8,:3]
    length=np.linalg.norm(seg,axis=1)
    value=brdf(z,w)
    m=int(z[11,3]);truth=int(z[12,3])
    signed=seg@z[13:13+m,:3].T
    bits=(signed>=0)@(1<<np.arange(m))
    clear=((truth>>bits)&1)==0
    unknown=(abs(signed)<=2e-6*length[:,None]).any(1)
    return rays(o,normalized(seg),length-.0004),value,clear,unknown

def prepare(z):
    o=z[1,:3]
    seg=z[2,:3];length=np.linalg.norm(seg)
    base=rays(o,np.stack([seg/length,z[3,:3]]),[length-.0004,z[3,3]])
    if z[1,3]>10:return base,None
    raw=z[32:416].reshape(128,3,4)
    keep=raw[raw[:,1,3]>0]
    l=np.linalg.norm(keep[:,0,:3].astype('f4'),axis=1)-np.float32(.0004)
    actual=rays(o,keep[:,1,:3],l)
    q,value,clear,unknown=dense(z)
    return np.vstack([base,actual,q]),(keep,value,clear,unknown)
def vec(q):return ' '.join(format(float(v),'.9g') for v in q)
def inspect(z,work,hit):
    role=int(z[1,3]);gpu=bool(z[2,3])
    r=dict(role=role,rawGPUClear=int(gpu),exactHit=int(hit[0,0]),roundedHit=int(hit[1,0]),
           t=round(hit[1,1],9) if hit[1,0]>=0 else '',size=int(z[11,3]))
    if role>10:
        r.update(weight=z[9,3])
        return r
    names='shape prior guarded sweep now then records anchor older buried'.split()
    r.update(zip(names,np.r_[z[17:19].ravel(),z[19,:2]].astype(int)))
    r['minimumEdge']=np.min(abs(z[13:13+r['size'],3])) if r['size'] else ''
    r['band']=2e-6*(z[19,3]+.0003)
    r['naiveBias']=vec(z[21,:3]*(int(r['now']==1)-int(r['roundedHit']<0)))
    count=int(z[20,3]);r['rings']=count
    if count==0:return r
    keep,value,clear,unknown=work
    accepted=hit[2:2+len(keep),0]<0;visible=hit[2+len(keep):,0]<0
    kind=keep[:,1,3].astype(int)
    weights=keep[:,0,3,None]*keep[:,2,:3]/count
    light=(kind!=2)|(keep[:,2,3]!=0)
    direct=brdf(z,normalized(keep[:,0,:3]+.0003*z[8,:3]))*keep[:,0,3,None]/count
    full=(visible[:,None]*value).reshape(2,-1,3).mean(1)
    r.update(samples=len(keep),explicit=int(np.sum(kind==2)),
             same=int(np.sum(np.linalg.norm(keep[:,0,:3]-z[2,:3],axis=1)<1e-6)),
             wrongActive=int(np.sum(accepted!=light)),wrongBypass=int(np.sum((kind!=2)&~accepted)),
             denseUnknown=int(unknown.sum()),denseWrong=int(np.sum(~unknown&(clear!=visible))),
             denseRawDark=int(np.sum(~clear&visible)),denseRawClear=int(np.sum(clear&~visible)),
             denseWrongDark=int(np.sum(~unknown&~clear&visible)),denseWrongClear=int(np.sum(~unknown&clear&~visible)),
             materialDouble=vec(direct[accepted].sum(0)),delivered=vec(z[20,:3]),replayed=vec(weights[light].sum(0)),
             actualDouble=vec(weights[accepted].sum(0)),dense=vec(full.mean(0)),
             split=vec(.5*abs(full[0]-full[1])))
    return r

def adjacent(z):
    # Straddle the nearest active projected edge without changing the
    # launch. Identify real geometry there even if the nominal segment misses.
    m=int(z[11,3])
    if not m:return np.empty((0,7))
    e=z[13+np.argmin(abs(z[13:13+m,3])),:3]
    v=z[2,:3]
    L=np.linalg.norm(v)
    w=normalized(v/L+np.array([[-1e-6],[1e-6]])*e)
    return rays(z[1,:3],w,np.full(2,L-.0004))

def review(d,k,raw,fields,args):
    frames=run.load(d/'track.json')
    cases=targets();seen=set()
    rows={};summary={}
    counters={45:'darkMidpoints',46:'openMidpoints',51:'openGuarded',52:'hardware',53:'simple',
              55:'blockedGuarded',57:'blockedSimple',58:'guardedDark',59:'guardedClear',
              60:'guardedConflict',61:'duplicate'}
    events=[x for x in raw.splitlines() if x.startswith('events ')]
    need(len(events)==args.frames,'missing guard states')
    for i,line in enumerate(events):
        v=list(map(int,line.split()[1:]))
        row={s:v[j] for j,s in counters.items()}
        row.update({name:n for name,n in zip(fields,v) if name.startswith('false')})
        summary[k+'-'+str(i)]=row
        path=d/('verify'+k)/('probe'+str(i))
        if not path.exists():continue
        picked=[]
        for z in np.fromfile(path,'<f4').reshape(-1,432,4).astype(float):
            key=(i,*map(int,z[0]))
            if z[1,3]==1 and key not in cases:continue
            if key in cases:seen.add(key)
            picked.append(('-'.join(map(str,key)),z,*prepare(z)))
        if not picked:continue
        vt.triangles(d,run.load(d/'sphere/scene.json'),frames[i])
        with (d/'rays').open('wb') as f:
            for _,z,q,_ in picked:np.vstack([q,adjacent(z)]).astype('<f8').tofile(f)
        subprocess.run([d/'ray'],cwd=d,check=True)
        hits=np.fromfile(d/'hits','<f8').reshape(-1,2)
        for key,z,q,work in picked:
            rec=inspect(z,work,hits[:len(q)])
            n=len(adjacent(z))
            other=hits[len(q):len(q)+n,0].astype(int)
            rec['sideHits']=' '.join(map(str,other))
            hits=hits[len(q)+n:]
            mesh=np.memmap(d/'mesh',dtype='<f4',mode='r').reshape(-1,3,3)
            for j in set([rec['exactHit'],rec['roundedHit'],*other])-{-1}:
                log('neighbor',j,mesh[j].tolist())
            del mesh
            name=k+'-'+key
            if name in rows:name+='-'+str(len(rows))
            rows[name]=rec
            log(name,rec)
        need(not len(hits),'hit count')
    log('unreplayed fixed sites',sorted(cases-seen))
    log('totals',{j:sum(q[j] for q in summary.values()) for j in next(iter(summary.values()))})
    if args.table:
        def append(path,data):
            old={r.pop('mode'):r for r in run.read(path)} if path.exists() else {}
            M.table(path,{**{j:x for j,x in old.items() if not j.startswith(k+'-')},**data})
        append(args.table,rows)
        append(args.table.with_name(args.table.stem+'_audit.csv'),summary)

def main(d):
    cli=argparse.ArgumentParser()
    cli.add_argument('--modes',default='O64 P64')
    cli.add_argument('--repair',action='store_true')
    cli.add_argument('--also',type=Path,help='also replay the actual simple omission locations in this prior table')
    cli.add_argument('--table',type=Path)
    cli.add_argument('--frames',type=int,default=30)
    args=cli.parse_args()
    keys=args.modes.split()
    need(set(keys)<={'O64','P64'},'current primary-owner scope')
    if args.also:
        for r in run.read(args.also):
            if r['role']!='13':continue
            _,i,x,y,l,j,*rest=r['mode'].split('-')
            extra.add((int(i),int(x),int(y),int(l),0))
    p.prepare(d,SimpleNamespace(scene='second',repair=args.repair),keys)
    run.put(d/'track.json',a.dynamic(run.load(d/'track.json')))
    build_cpu(d)
    for k in keys:
        e=p.exe(d,k).parent
        fields=install(e)
        raw=a.invoke(d,e,k,args.frames,'verify'+k)
        review(d,k,raw,fields,args)
if __name__=='__main__':scratch.managed(main)
