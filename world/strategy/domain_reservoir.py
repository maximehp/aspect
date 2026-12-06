"""Install fresh RIS and temporal plus spatial reservoir resampling in scratch."""
from finite import Path,need,subprocess
import source_history

def install(d,reuse=True,defensive=True):
    def patch(root,edit):
        p=root/'world.mm'
        s=p.read_text()
        # The comparison driver requires exactly two spherical lights.
        s=s.replace('16ull*W*H','24ull*W*H*2')
        s=s.replace('int visible=0,used=0;', 'int visible=0,used=0,spatial=0;')
        s=s.replace('for(int i=0;i<W*H;i++)if(p[4*i]==generation){','for(int i=0;i<W*H*a.lightCount;i++)if(p[6*i]==generation){')
        s=s.replace('visible++;used+=(p[4*i+3]>>16)>0x3c00;', 'visible++;used+=(p[6*i+5]&1)!=0;spatial+=(p[6*i+5]&6)!=0;')
        s=s.replace('history %u %u %d %d\\n",generation,lastCut,visible,used','history %u %u %d %d %d\\n",generation,lastCut,visible,used,spatial')
        if not reuse:
            s=s.replace('24ull*W*H*2','24ull')
        p.write_text(s)
        p=root/'finite.metal'
        s=p.read_text()
        decl='inline float3 sphereResponse('
        original=s[s.index(decl):]
        head=original[:original.index('#ifdef SOURCE_COHERENT')]
        head=head.replace('sphereResponse(','historyResponse(History h,')
        code=(Path(__file__).with_name('domain_reservoir.metal')).read_text()
        p.write_text(s+'\n#ifdef SOURCE_METHOD\n#define USE_HISTORY '+str(int(reuse))+'\n#define DEFENSIVE '+str(int(defensive))+'\n'+code+head+'''
    return intensity*((inside?1/r2:2/(d2*(1+c)))*invPi)*ris(scene,g,a,light,h);
#endif
}
#endif
''')
        edit('metal',' device const uint4 *older [[buffer(20)]],device uint4 *newer [[buffer(21)]],',' device const Reservoir *older [[buffer(20)]],device Reservoir *newer [[buffer(21)]],')
        edit('metal','    V v={h.clip,h.p.interpolate_at_center(),h.n,h.uv.interpolate_at_center()};\n    float2 o=', '''    V v={h.clip,h.p.interpolate_at_center(),h.n,h.uv.interpolate_at_center()};
    int2 prev=int2(-1);
    if(stamp[0]>stamp[1]){
        float3 dp=v.p+delta.xyz-old.eye.xyz;
        float z0=dot(dp,old.forward.xyz);
        if(z0>0){
            float2 ndc=float2(dot(dp,old.right.xyz)/length_squared(old.right.xyz),
                             -dot(dp,old.up.xyz)/length_squared(old.up.xyz))/z0;
            if(all(abs(ndc)<=1.01f))prev=int2(floor((.5f+.5f*ndc)*float2(3840,2160)));
        }
    }
    History history={older,newer,stamp[0],stamp[2]+id,prev,uint(h.clip.x)+3840*uint(h.clip.y)};
    float2 o=''')
        edit('metal','inline float4 opticalShade(V v,','inline float4 opticalShade(History history,V v,')
        edit('metal','return opticalShade(v,','return opticalShade(history,v,')
        edit('metal','direct+=sphereResponse(beamScene,','direct+=historyResponse(history,beamScene,')
        edit('metal','    L+=pointResponse(v.p,N,V,diffuse,f0,r,a,z,scene,plane MASK_PASS PRIMARY_BEAM);','''
    for(uint i=0;i<uint(a.lightCount);i++)
        L+=historyResponse(history,scene,beams,false,i,a.light[i].xyz,a.lampOptions[i].w,a.power[i].rgb,v.p,N,V,plane,diffuse,f0,r*r*r*r);''')
    source_history.install(d,patch)

def check():
    """Enumerate a changing two-site scalar reservoir and its reused estimate.

    The old dark site becomes the only positive contributor. Enumerate both
    two-proposal draws, their RIS winner and the previous two-winner reservoir.
    This tests the normalization identity in isolation from shader arithmetic.
    """
    import itertools,math
    def fresh():
        # Sites have unit combined mass, equal priors and unequal importance.
        q=(.25,.75)
        for a,b in itertools.product(range(2),repeat=2):
            for i in (a,b):
                yield .25*q[i]/(q[a]+q[b]),i,(q[a]+q[b])/(2*q[i])
    for floor in (.00001,.2):
        moments=[0.,0.,0.]
        for a,b in itertools.product(fresh(),repeat=2):
            wa=a[2]*((a[1]==0)+floor)
            wb=b[2]*((b[1]==0)+floor)
            for item,weight in ((a,wa),(b,wb)):
                p=a[0]*b[0]*weight/(wa+wb)
                answer=(wa+wb)/(2*((item[1]==0)+floor))*(item[1]==1)
                for j in range(3):moments[j]+=p*answer**j
        need(abs(moments[0]-1)<1e-12 and abs(moments[1]-.5)<1e-12,'reservoir normalization')
        print('old target floor, current mean, SD',floor,moments[1],math.sqrt(moments[2]-moments[1]**2))
if __name__=='__main__':check()
