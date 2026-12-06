"""Run one coherent discovery per overflow tile in the existing GPU walk."""
from clearance_run import M
def patch(e,k):
    t=lambda a,b:M.edit(e,'domain_tile.metal',a,b)
    f=lambda a,b:M.edit(e,'domain.metal',a,b)
    # The current depth prepass supplies a real visible point. The guess
    # of a launch normal never participates in the final exclusion test.
    mark='    float3 low=INFINITY,high=-INFINITY;'
    t(mark,mark+'\n    float3 anchor=0;')
    mark='        low=min(low,p);high=max(high,p);'
    t(mark,mark+'\n        if(j==136)anchor=p+.0003f*normalize(a.eye.xyz-p);')
    mark='    float3 l=simd_min(low),h=simd_max(high);'
    t(mark,mark+'\n    anchor=simd_sum(anchor);')
    mark='        b[i+1]=float4(valid?(h-l)*.5f+.00045f:float3(0),0);'
    t(mark,mark+'''
        for(uint j=0;j<a.lightCount;j++){
            device DomainCell &cell=reinterpret_cast<device DomainCell*>(b+as_type<uint>(b[0].x)+2*tiles)[j*tiles+tid];
            cell.edge[0]=as_type<uint4>(float4(any(anchor!=0)?anchor:b[i].xyz,0));
        }''')
    mark='    if(box.w==0)'
    t(mark,'    float3 anchor=as_type<float4>(cell.edge[0]).xyz;\n'+mark)
    # clearance code must be defined before domain_tile, wave readers after
    # sampleSupport. Extract the header emitted by clearance_run.patch.
    p=e/'domain.metal';s=p.read_text()
    i=s.index('#define CLEAR_REFINE ');j=s.index('// One traversal per active',i)
    h=s[i:j];p.write_text(s[:i]+s[j:])
    f('#include "domain_tile.metal"',h+'\n#include "domain_tile.metal"')
    mark='                    cell.n=13;return;'
    t(mark,'''                    float3 center=a.light[tid.y].xyz;
                    float3 q=center+normalize(anchor-center)*r;
                    ClearCert c=clearTrace(reinterpret_cast<device const uint*>(b),anchor,q,CLEAR_BUDGET);
                    *reinterpret_cast<device ClearCert*>(cell.edge)=c;
                    cell.n=13;return;''')
    f('        ClearCert c0=clearScout(g.atlas,a,0,empty);','''        ClearCert c0={};
        if(g.domainId){
            device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);
            device const DomainCell &cell=reinterpret_cast<device const DomainCell*>(b+g.atlas[0]+2*tiles)[light*tiles+g.domainId-1];
            if(cell.n==13)c0=*reinterpret_cast<device const ClearCert*>(cell.edge);
        }''')
    if k=='build':
        f('        if(g.domainId){\n            device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);','        if(false){\n            device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);')
