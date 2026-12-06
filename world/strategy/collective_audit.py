"""Diagnostic counters, excluded from all integrated clocks."""
import sys
sys.dont_write_bytecode=True
from collective import M,exe,run,invoke,need,re,np,log,shutil,persistent

def install(d):
    fields='requests blocked early clear eligible overflow fallback queued residual checked unsupported corrected moment heads links'.split()
    def inc(k,name='g.arcCount'):
        return f'atomic_fetch_add_explicit({name}+{8+fields.index(k)},1u,memory_order_relaxed);'
    def edit(f,x,y):M.edit(d,f,x,y)
    def many(f,x,y):
        p=d/f;s=p.read_text();need(x in s,'missing '+x);p.write_text(s.replace(x,y))
    edit('collective.h','newBufferWithLength:32 options:','newBufferWithLength:256 options:')
    edit('world.mm','*static_cast<uint32_t*>(arcs.args.contents)=0;','memset(arcs.args.contents,0,256);')
    edit('collective.h','    if(stages)printf("arc_ms',f'''
    printf("events");
    for(int i=8;i<{8+len(fields)};i++)printf(" %u",static_cast<uint32_t*>(arcs.args.contents)[i]);
    puts("");
    if(stages)printf("arc_ms''')
    f='domain.metal'
    edit(f,'    if(shape==3)return 0;',inc('requests')+'if(shape==3){'+inc('blocked')+'return 0;}')
    edit(f,'        if(projected>.002f){','        if(projected>.002f){'+inc('early'))
    edit(f,'clearIntegral(a,radius,clearResult))return clearResult;', 'clearIntegral(a,radius,clearResult)){'+inc('clear')+'return clearResult;}')
    edit(f,'        if(enqueueArc(g,a,m,light))return 0;',inc('eligible')+'if(enqueueArc(g,a,m,light)){'+inc('queued')+'return 0;}'+inc('overflow'))
    edit(f,'#if SOURCE_METHOD==32\n    if(!shape',inc('fallback')+'\n#if SOURCE_METHOD==32\n    if(!shape')
    f='collective.metal'
    edit(f,'head.base=float4(L,0);',inc('heads')+'head.base=float4(L,0);')
    edit(f,'job.previous=g.arcTail;', 'job.previous=g.arcTail;if(g.arcTail!=noArc)'+inc('links'))
    edit(f,'DomainMask m,uint count,uint lane){','DomainMask m,uint count,uint lane,device atomic_uint *audit){')
    edit(f,'            if(bandClear(scene,a.origin,t*test',inc('residual','audit')+'if(bandClear(scene,a.origin,t*test')
    edit(f,'        if(sampleSupport(2,m,seg)!=2){',inc('checked','audit')+'if(sampleSupport(2,m,seg)!=2){'+inc('unsupported','audit'))
    edit(f,'            if(bandClear(scene,a.origin,seg))correction+=mass*sourceBRDF(a,w);','if(bandClear(scene,a.origin,seg)){'+inc('corrected','audit')+'correction+=mass*sourceBRDF(a,w);}')
    edit(f,'    if(moment.w>0){','    if(moment.w>0){if(!lane)'+inc('moment','audit'))
    edit(f,'constant Frame &f,uint lane){','constant Frame &f,uint lane,device uint *counts){')
    edit(f,'job.mask,ARC_RINGS,lane);','job.mask,ARC_RINGS,lane,reinterpret_cast<device atomic_uint *>(counts));')
    edit(f,'kernel void arcEvaluate(device const uint *count','kernel void arcEvaluate(device uint *count')
    many(f,'weightedArc(scene,jobs[i],f,lane)','weightedArc(scene,jobs[i],f,lane,count)')
    persistent.host(d/'world')
    return fields

def audit(d,modes,poses=(0,6),extra=''):
    fs=run.load(d/'track.json')
    track=d/'audit.json';run.put(track,[fs[i] for i in poses])
    rows={}
    for k in modes:
        root=d/('audit'+k)
        shutil.copytree(exe(d,k).parent,root)
        fields=install(root)
        out=invoke(d,k,k+'audit',2,extra,path=root/'world',frames=track)
        events=np.array([s.split()[1:] for s in out.splitlines() if s.startswith('events ')],int)
        jobs=np.array(re.findall(r'arc_attempted=(\d+) arc_queued=(\d+)',out),int)
        need(events.shape==(2,len(fields)) and len(jobs)==2,'missing audit')
        for i,key in enumerate(poses):
            row=dict(zip(fields,events[i]))
            need(row['requests']==sum(row[x] for x in ('blocked','early','clear','queued','fallback')),'unbalanced')
            need(row['eligible']==jobs[i,0]==row['queued']+row['overflow'] and jobs[i,1]==row['queued']==row['heads']+row['links'],'delivery')
            log(k,key,row)
            rows[k+'-'+str(key)]=row
    return rows
