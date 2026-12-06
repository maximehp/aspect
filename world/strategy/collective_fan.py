"""Price equal-input optical alternatives through real delivery and fallback."""
from moment import edit,here
import shutil,persistent

target='    return f.power[job.light].rgb*scale*integrateVisible<ARC_MODE!=1>(scene,a,job.mask,ARC_RINGS,lane);'
def fan(path):
    s=(here/'fair.metal').read_text()
    a=s[:s.index('template<uint Count,bool Warp,bool Trace>')]
    z=s[s.index('inline float2 fairZone('):s.index('inline float3 zoneRule(')].rsplit('template<',1)[0]
    z+=s[s.index('inline bool merged('):s.index('inline float3 snapStatus(')]
    z=z.replace(',device const float2 *angles','')
    z=z.replace('ringRule<64,true>(scene,a,original,angles)',
                'integrateVisible<true>(scene,a,original,64,simd_prefix_exclusive_sum(1u))')
    edit(path,'collective.metal','inline float3 weightedArc(',a+z+'\ninline float3 weightedArc(')
    edit(path,'collective.metal',target,
         '    DomainMask m=job.mask;return f.power[job.light].rgb*scale*snapRule<4,2,8>(scene,a,m);')

def spiral(path,mask):
    def change(a,b):edit(path,'collective.h',a,b)
    change('jobs,results,args;','jobs,results,args,angles;')
    change('    arcs.size=compute(','''    arcs.angles=[dev newBufferWithLength:4096*8 options:MTLResourceStorageModeShared];
    check(arcs.angles!=nil,@"angle table");
    auto angle=(float*)arcs.angles.contents;
    for(int j=0;j<4096;j++){
        double x=2*M_PI*(j+.5)*.6180339887498948482;
        angle[2*j]=cos(x);angle[2*j+1]=sin(x);
    }
    arcs.size=compute(''')
    change('        if(!phase){','        if(!phase){\n            [q setBuffer:arcs.angles offset:0 atIndex:5];')
    def m(a,b):edit(path,'collective.metal',a,b)
    m('constant Frame &f,uint lane){','constant Frame &f,uint lane,device const float2 *angles){')
    m('device float4 *results [[buffer(4)]],texture2d','device const float2 *angles [[buffer(5)]],device float4 *results [[buffer(4)]],texture2d')
    for a in ['L+=','value=']:
        m(a+'weightedArc(scene,jobs[i],f,lane)',a+'weightedArc(scene,jobs[i],f,lane,angles)')
    m(target,'''    float3 sum=0;
    DomainMask m=job.mask;
    for(uint j=lane;j<4096;j+=32){
        float q=(j+.5f)/4096;
        float2 uv=angles[j];
        float3 w;
        float3 seg=sourceSegment(a,q,sqrt(q)*(uv.x*a.X+uv.y*a.Y),w);
        uint state=MASK;
        if(state==3)continue;
        if(!state&&!bandClear(scene,a.origin,seg))continue;
        sum+=sourceBRDF(a,w);
    }
    return f.power[job.light].rgb*scale*(simd_sum(sum)/4096);'''.replace('MASK','sampleSupport(2,m,seg)' if mask else '0'))
    persistent.host(path/'world')

def install(d,modes):
    for k in sorted(set('H' if m[0]=='G' else m[0] for m in modes)&set('HAVKW')):
        path=d/k
        shutil.copytree(d/'engine',path)
        if k=='H':fan(path)
        elif k=='W':
            s=(here/'fair.metal').read_text()
            z=s[s.index('inline bool nominalOpen('):s.index('template<uint Panels,uint Count,bool Closed,bool Trace>')]
            edit(path,'collective.metal','inline float3 weightedArc(',z+'\ninline float3 weightedArc(')
            edit(path,'collective.metal',target,
                 '    DomainMask m=job.mask;return f.power[job.light].rgb*scale*fairResidual<32,true,false>(scene,a,m,float3(0));')
        elif k=='K':
            import collective_pack
            collective_pack.install(path)
        else:spiral(path,k=='V')
