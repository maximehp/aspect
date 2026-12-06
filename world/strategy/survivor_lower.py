"""Alternate lowerings of the same ordered support update, before shader compilation."""
import moment as M

def fused(s):
    # Rejoin the existing masked material and ray loop so partial, complete
    # and uncertain lanes reach the same instruction instead of two tails.
    start=s.index('inline float3 surviving(')
    end=s.index('inline float3 domainResponse(',start)
    op=s[start:s.index('    // Only ordinary hardware resolves',start)]
    op=op.replace('inline float3 surviving(','inline LiveSet surviving(')
    op=op.replace('uint light,thread const DomainMask &m){','uint light,thread const DomainMask &m,thread float3 &sum){')
    op=op.replace('    float3 sum=0;','')
    s=s[:start]+op+'    return live;\n}\n'+s[end:]
    mark='    if(g.primaryClear&&!shape&&!a.inside)return surviving(scene,g,a,radius,light,m);'
    M.need(s.count(mark)==1,'join anchor')
    s=s.replace(mark,'''    LiveSet remaining=allLive();
    if(g.primaryClear&&!shape&&!a.inside){
        remaining=surviving(scene,g,a,radius,light,m,sum);
        if(!liveCount(remaining))return sum/float(EMITTER_COUNT);
    }''')
    at=s.index('        float3 rule=emitterRule[j];',s.index('    LiveSet remaining=allLive();'))
    return s[:at]+'''        if(!(remaining.w[j>>5]&(1u<<(j&31))))continue;
'''+s[at:]

def adaptive(s):
    # Demand must pay for another address lookup and cone projection.
    # Stop after two consecutive weak returns, also on clear or unknown hits.
    return s.replace('    for(uint i=0;i<budget;i++){','''    uint stale=0;
    #pragma clang loop unroll(disable)
    for(uint i=0;i<budget;i++){''').replace(
      'if(left<10||(i>=2&&strength<3))break;', '''if(left<8||stale>=2)break;
        stale++;''').replace('                if(score>strength){','''                if(score>3)stale=0;
                if(score>strength){''')

def spread(s):
    # Do not revisit neighborhoods merely because earlier sites survived.
    # Exclusions here affect scheduling only. The ordinary residual loop
    # still resolves every physically undecided site.
    return s.replace('    uint budget=PROBES;', '    LiveSet unseen=live;\n    uint budget=PROBES;').replace(
       '        uint j=chooseSite(bank,live,i);','''        for(uint c=0;c<SW;c++)unseen.w[c]&=live.w[c];
        if(!liveCount(unseen))break;
        uint j=chooseSite(bank,unseen,i);
        for(uint c=0;c<SW;c++)unseen.w[c]&=~bank.p[(17*4*64+j)*SW+c];''')

def clustered_order(n):
    # Coherent quadrature belongs in the construction of the rule.
    # Arrange four nearby directions in each nibble before any contact
    # arrives. Old complete masks consume the unchanged original order.
    import math
    M.need(n>=4 and n&(n-1)==0,'balanced strata use powers of two')
    points=[]
    for i in range(n):
        angle=2*math.pi*(i+.5)*.6180339887498948482
        r=math.sqrt((i+.5)/n)
        points.append((r*math.cos(angle),r*math.sin(angle)))
    def leaves(ids):
        if len(ids)==4:return [sorted(ids)]
        span=[max(points[i][k] for i in ids)-min(points[i][k] for i in ids) for k in (0,1)]
        ids=sorted(ids,key=lambda i:points[i][int(span[1]>span[0])])
        return leaves(ids[:len(ids)//2])+leaves(ids[len(ids)//2:])
    return sum(sorted(leaves(range(n))),[])

def cluster(e,s,n):
    order=clustered_order(n)
    data=','.join(map(str,order))
    M.edit(e,'domain.h','        double x[N],y[N];','        const unsigned order[N]={'+data+'};\n        double x[N],y[N];')
    M.edit(e,'domain.h','double a=2*M_PI*(i+.5)*.6180339887498948482,r=sqrt((i+.5)/N);',
           'double a=2*M_PI*(order[i]+.5)*.6180339887498948482,r=sqrt((order[i]+.5)/N);')
    a=s.index('struct LiveSet')
    b=s.index('inline float3 domainResponse(',a)
    return s[:a]+'constant uint nearby[EMITTER_COUNT]={'+data+'};\n'+s[a:b].replace('emitterRule[j]','emitterRule[nearby[j]]')+s[b:]

def legacy(s):
    # Width extension of the old two-fixed-site contact rule. Preserve
    # its absolute mask score, including overlaps, and shared residual tail.
    s=s.replace('LiveSet live=allLive(),gone=initialDark(bank,a,m);','LiveSet live=allLive(),gone={};')
    s=s.replace('        uint j=chooseSite(bank,live,i);','''        uint j=i;
        if(j>=EMITTER_COUNT||!(live.w[j>>5]&(1u<<(j&31))))continue;''')
    s=s.replace('uint score=left-liveCount(live);','uint score=1+liveCount(removed);')
    return fused(s)

def lanes(s,n):
    """Scalarize live words, never dynamically address them in the inner ray loop."""
    M.need(n>=32 and not n%32,'complete words required')
    W=n//32
    select=''.join(f'case {i}:return b.w[{i}];' for i in range(W))
    clear=''.join(f'if((j>>5)=={i})live.w[{i}]&=~(1u<<(j&31));' for i in range(W))
    mark='inline uint chooseSite('
    helper='inline uint laneWord(LiveSet b,uint j){switch(j){'+select+'default:return 0;}}\n'
    s=s.replace(mark,helper+mark)
    a=s.index('            for(uint k=start>>5;')
    b=s.index('            if(j==EMITTER_COUNT)',a)
    # Only three rank anchors. Resolve each possible starting interval
    # against constant-indexed words. No per-thread stack indexing.
    query=''
    for c in range(3):
        first=c*n//3
        query+=f'            if(c=={c}){{\n'
        for k in range(first//32,W):
            mask=first%32 if k==first//32 else 0
            query+=f'                {{uint v=b.w[{k}]&(~0u<<{mask});if(j==EMITTER_COUNT&&v)j={32*k}+ctz(v);}}\n'
        query+='            }\n'
    s=s[:a]+query+s[b:]
    s=s.replace('live.w[j>>5]&=~(1u<<(j&31));',clear)
    a=s.index('#if COMPACT')
    b=s.index('        float3 rule=emitterRule[j]',a)
    return s[:a]+'''    #pragma clang loop unroll(disable)
    for(uint k=0;k<SW;k++)for(uint rest=laneWord(live,k);rest;rest&=rest-1){
        uint j=k*32+ctz(rest);
'''+s[b:]

def adaptive_rule(s):
    # Same nominal nodes and cutoff as G at every reader. All-black
    # pilots must use the full rule. Failed pilots never contract later.
    start=s.index('    bool smooth=!a.inside',s.index('inline float3 domainResponse('))
    return s[:start]+'''    if(shape==3)return 0;
    uint seed=sourceHash(sourceHash(light)+37u);
    float3 lo=INFINITY,hi=0;
    for(uint i=0;i<4;i++){
        float3 t=sourceSample(scene,g,false,a,sourceSite(i,4,seed));
        lo=min(lo,t);hi=max(hi,t);
        if(!any(lo>0)||!all(hi-lo<=.08f*hi))break;
    }
    if(any(lo>0)&&all(hi-lo<=.08f*hi)){
        uint count=max(4u,(EMITTER_COUNT+7u)/8u);
        float3 value=0;
        for(uint j=0;j<count;j++){
            float q=(j+.5f)/float(count);
            float3 t=emitterRule[j],w;
            float3 v=sourceSegment(a,q,sqrt(q)*(t.y*a.X+t.z*a.Y),w);
            uint answer=sampleSupport(shape,m,v);
            if(answer==3||dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)continue;
            if(answer||bandClear(scene,a.origin,v))value+=sourceBRDF(a,w);
        }
        return value/float(count);
    }
'''+s[start:]

def ordinary_cluster(e,n):
    """Use the same nominal clustered one-of-four rule without compiled geometry."""
    order=','.join(map(str,clustered_order(n)))
    M.edit(e,'beams.metal','    uint domainId;\n#endif','    uint domainId;\n#endif\n    uint sampleID;')
    mark='#if SOURCE_METHOD>=23\n    beams.domainId=1+'
    M.edit(e,'world.metal',mark,'    beams.sampleID=uint(h.clip.x)+3840*uint(h.clip.y);\n'+mark)
    M.edit(e,'finite.metal','value=conventionalSource(scene,g,masked,a,seed);','value=conventionalSource(scene,g,masked,a,light);')
    p=e/'source_controls.metal'
    s=p.read_text()
    s=s[:s.index('inline float3 conventionalSource(')]+"""
constant uint nearby[EMITTER_COUNT]={"""+order+"""};
inline float3 conventionalSource(instance_acceleration_structure scene,BeamReader g,
                                bool masked,SourceCap a,uint light){
    uint key=sourceHash(g.sampleID+0x9e3779b9u*light);
    float3 sum=0;
    for(uint j=0;j<EMITTER_COUNT/4;j++){
        uint rank=sourceHash(key+j)>>30;
        float3 rule=emitterRule[nearby[4*j+rank]];
        sum+=sourceDisk(scene,a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y));
    }
    return sum*(4.f/float(EMITTER_COUNT));
}
"""
    p.write_text(s)
