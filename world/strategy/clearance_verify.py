"""Untimed native proof checks under the same hardware segment contract."""
from clearance_run import *
import domain_counts
def counters(e):
    M.prepare_variant(domain_counts,e)
    def edit(name,s,t):M.edit(e,name,s,t)
    def f(s,t):edit('domain.metal',s,t)
    edit('world.metal','counts+uint(h.clip.x)+3840*uint(h.clip.y)','counts+3*64*((uint(h.clip.x)+3840*uint(h.clip.y))&8191u)')
    edit('world.mm','        printf("actual_queries=%llu\\n",total);',r'''
        (void)total;
        for(unsigned k=0;k<64;k++){
            unsigned long long h[3]={};
            for(unsigned i=0;i<8192;i++)for(unsigned j=0;j<3;j++)h[j]+=qc[3*(64*i+k)+j];
            if(h[1])printf("clear %u %llu %llu %llu\n",k,h[0],h[1],h[2]);
        }''')
    edit('source.metal','    float3 H=normalize(a.V+w);','    atomic_fetch_add_explicit(a.count+2,1u,memory_order_relaxed);float3 H=normalize(a.V+w);')
    f('inline bool bandClear(instance_acceleration_structure scene,','inline bool countedClear(instance_acceleration_structure scene,device atomic_uint *counter,')
    p=e/'domain.metal';s=p.read_text().replace('bandClear(scene,a.origin,','countedClear(scene,a.count,a.origin,')
    raw=s[s.index('inline bool countedClear('):].split('\n}')[0]+'\n}'
    p.write_text(s.replace(raw,raw.replace('countedClear(instance_acceleration_structure scene,device atomic_uint *counter,','bandClear(instance_acceleration_structure scene,')+'\n'+raw.replace('    return pick.intersect','    atomic_fetch_add_explicit(counter,1u,memory_order_relaxed);return pick.intersect')))
    f('    // Instrumentation hook.','    clearBin(a,0);')
def install(e,history=False):
    counters(e)
    def f(s,t):M.edit(e,'domain.metal',s,t)
    marker='inline float3 domainResponse('
    f(marker,(M.here/'clearance_audit.metal').read_text()+'\n'+marker)
    f('        // Clear launch audit','''        if(simd_is_first()){
            clearBin(a,1+c0.info.x,c0.info.w);
            if(c0.info.x==3){
                device const float4 *p=reinterpret_cast<device const float4*>(g.atlas)+2*g.atlas[7];
                device const float4 *f=p+c0.info.y;
                float3 normal=normalize(cross(f[1].xyz-f[0].xyz,f[2].xyz-f[0].xyz));
                float3 x=f[0].xyz+p[c0.info.z].xyz,q=clearPoint(a,0);
                bool lo=abs(dot(normal,a.origin-x))<.001f,hi=abs(dot(normal,q-x))<.001f;
                clearBin(a,57+uint(lo)+2*uint(hi),bandClear(scene,a.origin,q-a.origin));
            }
#if CLEAR_PAIR
            clearBin(a,5+c1.info.x,c1.info.w);
#endif
        }
        clearAudit(scene,a,light,firstClear,nextClear);''')
    f('            // Clear answer audit','''            if(dot(a.N,w)>0&&dot(a.plane,a.V)*dot(a.plane,w)>=0&&length(seg)>.0006f){
                bool actual=bandClear(scene,a.origin,seg);
                uint tag=uint(clearUse(firstClear,a.origin,seg));
#if CLEAR_PAIR
                tag+=2*uint(next);
#endif
                clearBin(a,11+tag,actual,yes&&!actual);
                if(yes)clearBin(a,15,any(a.origin!=firstClear.c.start.xyz),all(a.origin+seg==firstClear.c.end.xyz));
            }''')
    if history:
        import clearance_history
        clearance_history.install(e)
    else:
        import clearance_witness
        clearance_witness.install(e)
    M.cached_build(['sh',e/'build.sh'],check=True)
def report(scene,k,raw):
    import clearance_witness
    clearance_witness.report(raw)
    out=np.zeros((64,3),dtype='int64')
    for row in re.findall(r'^clear (.*)$',raw,re.M):
        b,*v=map(int,row.split());out[b]+=v
    need(out[10,1]>0,'inactive')
    for i in np.nonzero(out[:,1])[0]:log('bin',scene,k,i,*out[i])
    log('result',scene,k,'rays requests material',*out[0],'open',out[15,1],'wrong',out[11:15,2].sum(),out[20:24,2].sum())
def check(d,a):
    base=None
    for k in a.modes:
        q,_=pair(d,d/k,k,'im'+k)
        if k=='o':base=q
        need(base is not None,'put o first')
        reach_sector.diff(a.scene,k,q,base)
        if k in ('o','H'):continue
        e=d/('audit'+k);shutil.copytree(d/k,e)
        install(e,getattr(a,'history',False))
        y,raw=pair(d,e,k,'check'+k)
        reach_sector.diff(a.scene,k+' audit',y,q)
        report(a.scene,k,raw)
