"""Full nominal decision and additional support counters independent of timing."""
from shared_run import *
def install(e):
    limit=1920 if 'spill?1920u' in (e/T).read_text() else 640
    M.prepare_variant(M.f.domain_counts,e)
    def edit(file,a,b):M.edit(e,file,a,b)
    def f(a,b):edit(D,a,b)
    def t(a,b):edit(T,a,b)
    edit('world.metal','counts+uint(h.clip.x)+3840*uint(h.clip.y)','counts+3*64*((uint(h.clip.x)+3840*uint(h.clip.y))&8191u)')
    edit('world.mm','        printf("actual_queries=%llu\\n",total);',r'''
        for(unsigned k=0;k<64;k++){
            unsigned long long h[3]={};
            for(unsigned i=0;i<8192;i++)for(unsigned j=0;j<3;j++)h[j]+=qc[3*(64*i+k)+j];
            if(h[1])printf("audit %u %llu %llu %llu\n",k,h[0],h[1],h[2]);
        }
        unsigned long long visits=0,cells=0,folded=0,early=0,unknown=0,dark=0,held=0,limited=0;
        auto a=(uint32_t*)engine.beams.atlas.contents;
        unsigned slots=32400;auto base=a+4*(a[0]+2*slots);
        for(unsigned i=0;i<slots*engine.a.lightCount;i++){
            auto p=base+48*i;
            if((p[0]&255)!=13)continue;
            cells++;visits+=(p[0]>>8)&2047;folded+=(p[0]>>19)&2047;
            early+=(p[0]>>30)&1;limited+=(p[0]>>31)&1;held+=p[1];
            unknown+=__builtin_popcount(p[4]);dark+=__builtin_popcount(p[5]);
        }
        printf("walk %llu %llu %llu %llu %llu %llu %llu %llu\n",cells,visits,folded,early,limited,unknown,dark,held);''')
    slots=re.search(r'#define WALK_SLOTS (\d+)',(e/T).read_text())
    if 'float4 slabs[4];' in (e/T).read_text():edit('world.mm','auto p=base+48*i;','auto p=base+64*i;')
    if slots and int(slots[1])>2:edit('world.mm','auto p=base+48*i;','auto p=base+%d*i;'%(48+4*int(slots[1])))
    edit('source.metal','    float3 H=normalize(a.V+w);','    atomic_fetch_add_explicit(a.count+2,1u,memory_order_relaxed);float3 H=normalize(a.V+w);')
    text=(e/D).read_text()
    start=text.index('inline bool bandClear(');end=text.index('\n}',start)+2
    raw=text[start:end].replace('bandClear(','bandClearRaw(')
    f('inline bool bandClear(instance_acceleration_structure scene,','inline bool bandClear(instance_acceleration_structure scene,device atomic_uint *counter,')
    (e/D).write_text((e/D).read_text().replace('bandClear(scene,a.origin,','bandClear(scene,a.count,a.origin,'))
    f('    return pick.intersect(ray(origin,seg/len,','    atomic_fetch_add_explicit(counter,1u,memory_order_relaxed);return pick.intersect(ray(origin,seg/len,')
    f('uint unknown,full,overflow;','uint unknown,full,overflow,saved,oldSize,oldTruth;float3 oldEdge[4];')
    t('    bool spill=false;','    bool spill=false,early=false;uint folded=0;')
    t('                    spill=true;','                    spill=true;++folded;')
    t('if((unknown|full)==~0u)break;','if((unknown|full)==~0u){early=true;break;}')
    t('        cell.n=13;','        cell.n=13|(visited<<8)|(folded<<19)|(uint(early)<<30)|(uint(visited>%du)<<31);'%limit)
    t('    uint n=cell.n;','    uint n=cell.n&255;')
    mark='#if WALK_HOLD\n    if(suffix'
    t(mark,'''    if(suffix){
        m.saved=1;m.oldSize=m.size;m.oldTruth=m.truth;
        for(uint i=0;i<4;i++)m.oldEdge[i]=m.edge[i];
    }
'''+mark)
    mark='inline float3 domainResponse('
    code=(M.here/'shared_audit.metal').read_text()
    if 'float launch=max(' in (e/T).read_text():
        code=code.replace('inline void checkLaunch',(M.here/'shared_contacts.metal').read_text()+'\ninline void checkLaunch')
        code=code.replace('    if(seed&127)return;','    probes(scene,a,m,prior,shape,D,radius,seed);\n    if(seed&127)return;'.replace('D,radius','D,r'))
    f(mark,raw+'\n'+code+'\n'+mark)
    f('    // Instrumentation hook.', '''    tally(a,0);
    uint tags=0;
    DomainMask prior={};
    checkLaunch(scene,a,light,D,radius,m,shape,prior,tags);''')
    mark='uint answer=remap?shape:walkSupport(shape,m,seg,D,radius);'
    f(mark,mark+'''
        if(m.overflow&&dot(a.N,w)>0&&dot(a.plane,a.V)*dot(a.plane,w)>=0&&length(seg)>.0006f)
            tags|=checkSegment(scene,a,seg,m,prior,answer,false);'''+('\n'+(M.here/'shared_packets.metal').read_text() if 'uint reach=~(unknown|full);' in (e/T).read_text() else ''))
    mark='    return sum/float(EMITTER_COUNT);\n}'
    text=(e/D).read_text();i=text.rindex(mark)
    (e/D).write_text(text[:i]+'    if(m.overflow)tally(a,8+tags);\n'+text[i:])
    M.cached_build(['sh',e/'build.sh'],check=True)
def report(scene,k,raw):
    out=np.zeros((64,3),dtype='int64')
    for row in re.findall(r'^audit (.*)$',raw,re.M):
        b,*v=map(int,row.split());out[b]+=v
    walk=np.array([list(map(int,x.split())) for x in re.findall(r'^walk (.*)$',raw,re.M)])
    need(len(walk)==2 and out[1,1]==out[8:16,1].sum(),'audit alignment')
    log('walk',scene,k,*walk.sum(0))
    for i in np.nonzero(out[:,1])[0]:log('audit',scene,k,i,*out[i])
    log('work',scene,k,*out[0],'new open dark',out[17,1],out[18,1],
        'wrong nominal extra',out[16:22,0].sum(),out[32:38,0].sum())
