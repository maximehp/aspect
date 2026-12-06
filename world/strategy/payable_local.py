"""Joint unknown-domain sampling and positive response, per nearby group of four."""
from survivor_lower import clustered_order

def lower(e,M,n,source,rate):
    data=','.join(map(str,clustered_order(n)))
    M.edit(e,'domain.h','        double x[N],y[N];','        const unsigned order[N]={'+data+'};\n        double x[N],y[N];')
    M.edit(e,'domain.h','double a=2*M_PI*(i+.5)*.6180339887498948482,r=sqrt((i+.5)/N);',
           'double a=2*M_PI*(order[i]+.5)*.6180339887498948482,r=sqrt((order[i]+.5)/N);')
    M.edit(e,'domain.h','float((j+.5)/N)','float((order[j]+.5)/N)')
    source=source.replace('emitterRule[j]','emitterRule[nearby[j]]')
    source=source.replace('inline float4 node(','constant uint nearby[EMITTER_COUNT]={'+data+'};\ninline float4 node(')
    source=source.replace('    uint tried=0,','''    uint seed=sourceHash(g.positiveKey+light*0x9e3779b9u+SCHEDULE);
    bool model=RATE&&eligible(a);
    float3 partial=0;
    Lobe p={};if(model)p=fit(a);
    LiveSet accepted={};
    device const float4 *basis=reinterpret_cast<device const float4*>(bank.p+(4352+EMITTER_COUNT)*SW);
    uint tried=0,''')
    source=source.replace('            uint bit=ctz(rest),j=k*32+bit;\n            rest&=rest-1;', '''
            uint start=ctz(rest)&~3u,tile=(rest>>start)&15u;
            rest&=~(15u<<start);
            uint size=popcount(tile),id=8*k+start/4;
            // Draw one uniform rank among the still uncertain sites.
            // Uniform 32-bit rank rounding for size three changes each
            // representable inverse weight by less than one float ulp.
            uint rank=mulhi(sourceHash(seed+id*0x9e3779b9u),size);
            uint active=tile;
            while(rank){active&=active-1;--rank;}
            uint bit=start+ctz(active),j=k*32+bit;''')
    source=source.replace('            open.w[k]|=1u<<bit;', '''
            if(!model){partial+=float(size)*sourceBRDF(a,w);continue;}
            // Predict the entire nearby surviving cluster as positive.
            // Correct its *weighted observed contribution*, with either
            // residual sign. Correction sampling is independent of rays.
            accepted.w[k]|=tile<<start;
            if(((id+sourceHash(g.positiveKey+light*17u+SHIFT))&(RATE-1u))==0){
                float4 m=basis[257+k*1025+256*(start>>3)+(tile<<(start&4u))];
                partial+=float(RATE)*(float(size)*sourceBRDF(a,w)-lobe(p,m));
            }''')
    source=source.replace('    return price(a,bank,open,','''    if(model&&liveCount(accepted))partial+=lobe(p,selected(basis,accepted));
    return partial/float(EMITTER_COUNT)+price(a,bank,open,''')
    # The rank distribution must not depend on previous sampled hits.
    # Keep the original group and retire the chosen direction at zero
    # if a later contact has since covered it.
    source=source.replace('    uint tried=0,','    LiveSet fixed=u.possible; removeBits(fixed,u.dark);\n    uint tried=0,')
    source=source.replace('tile=(rest>>start)&15u','tile=(fixed.w[k]>>start)&15u')
    source=source.replace('            rest&=~(15u<<start);','            uint possible=rest; rest&=~(15u<<start);')
    source=source.replace('uint bit=start+ctz(active),j=k*32+bit;','uint bit=start+ctz(active),j=k*32+bit;if(!(possible&(1u<<bit)))continue;')
    return '#define RATE '+str(rate)+'\n#define SCHEDULE 0u\n'+source
