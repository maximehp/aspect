"""Larger equal-input queues and leaner conventional competitors."""
from pathlib import Path
import csv,sys
def modes(jobs):
    keep=set('Ref1 Ref2 Deep1 Deep2 Scale Status AwayWork AwaySigns AwayL AwayQ AwayLaneStatus Disk Strip32 Lane32 Full32 Full2048 Curve4_0_0 Curve4_8_32 Quick Quick8 Hardware1024 Hardware16384 Mask128 Mask1024 Mask16384 Pair64 Warp128 CV64 CV256 Band32 Band64 Warp64 Contour Snap42_8 Snap63_32 LaneDisk LaneJet LaneTrue LaneRaw LaneTrue2 LaneTrueJet LaneSnap0 LaneSnap8 LaneTrueR8'.split())
    extra=[('Snap11','denseFan<1,1>'),('Snap21','denseFan<2,1>'),('Snap22','denseFan<2,2>'),
           ('LaneSnap11','posScalar<1,false,0,1>'),('LaneSnap21','posScalar<2,false,0,1>'),
           ('LaneSnap22','posScalar<2,false,0,2>'),('LaneRawRay','denseHardware'),('LaneMask64','denseMask<64>'),
           ('LaneMask1024','denseMask<1024>'),('LaneFast','posScalar<1,true>')]
    for panels,radial in [(3,1),(3,2),(4,2),(6,3)]:
        extra.append((f'SnapBare{panels}{radial}',f'denseFan<{panels},{radial}>'))
        if panels!=4:extra.append((f'LaneSnapBare{panels}{radial}',f'posScalar<{panels},false,0,{radial}>'))
    return jobs[:12]+[v for v in jobs[12:] if v[0] in keep]+extra

def source(root,edit):
    path=root/'domain.metal'
    if '(hash&255u)==0u' in path.read_text():
        edit('domain.metal','(hash&255u)==0u','(hash&15u)==0u')
    else:
        edit('domain.metal','(hash&15u)==0u','(hash&0u)==0u')
    s=Path(__file__).with_name('fair.metal').read_text()
    s=s[s.index('template<uint Count>\ninline float3 maskedRule('):s.index('// Independent full-support signed correction.')]
    return s.replace('maskedRule(','denseMask(').replace('j=simd_prefix_exclusive_sum(1u)','j=0').replace('j+=32','j++').replace('simd_sum(sum)','sum')+'''
template<uint P,uint R>
inline float3 denseFan(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &original,device const float2 *angles){
    DomainMask m=original;merged(m);bool bad=false;
    float3 v=fairEdge<P,false,R>(a,m,simd_prefix_exclusive_sum(1u),bad);
    v=simd_sum(v);
    if(simd_any(bad)||!all(isfinite(v)))return ringRule<64,true>(scene,a,original,angles);
    return v;
}
inline float3 denseHardware(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &,
                             device const float2 *angles){return posOrdinary(scene,a,angles);}
'''
def footprint(d,out):
    with (Path(d)/'packed/frames.csv').open() as f:
        for row in csv.DictReader(f):print('collector',row)
    print('harness',out.splitlines()[-1])
