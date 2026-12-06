"""Experimental direct visibility control for the live adapter only.

Use bench.py --block, which owns disposable files. For manual reproduction
run python3 block.py WORLD NEW_TEMP_DIR and install from the generated
world/adapters/godot/install.py in a fresh project copy. Run compatibility
lighting with ASPECT_HARD_RAYS=0 and ASPECT_LIVE_OWNER=0 on that build. Remove both scratch trees afterwards.

Keep authored photometry, material shading and direct point/spot positions.
Force geometric visibility on direct paths including reflected shading.
For a finite lamp originally exempt from shadows, nominate one enclosing
instance each pose using six axis rays through the current acceleration
structure. Five closest hits must agree on an outward-facing backlit
instance. Allow exactly one outward crossing of its backlit surface as
the first covered hit, so a lamp inside a shell can illuminate the room.
Retain intervening blockers. No asset identifiers, measured bulb radii,
scene coordinates, added return or cross-frame reuse enter the decision.

This heuristic cannot certify enclosure. Sparse probes ignore cutout alpha
during nomination, depend on shading normals and can flip with motion.
Open or disconnected meshes can fool the vote. Segment tests use the
existing alpha threshold, fixed ray offsets, strict depth advance and
64-hit limit, so coincident sheets can be skipped. Hard point lighting
cannot reproduce an extended emitter, glass attenuation or diffuse bounce.
The compatibility and enhanced main paths stay unchanged. See the
game report and PHYSICAL.md for paired evidence and pending checks.
"""
import sys, shutil
from pathlib import Path
if len(sys.argv)!=3:
    raise SystemExit('usage: block.py WORLD NEW_TEMP_DIR')
src, dest = (Path(x).resolve() for x in sys.argv[1:])
if dest.is_relative_to(src):
    raise SystemExit('Use a scratch destination outside World')
dest.mkdir()
for name in ('engine','adapters/godot'):
    shutil.copytree(src/name,dest/'world'/name,ignore=shutil.ignore_patterns('__pycache__','world','*.dylib'))
engine=dest/'world/engine'
def patch(name,a,b,n=1):
    p=engine/name
    data=p.read_text()
    if data.count(a)!=n: raise ValueError(f'{name} changed. Review control patch at {a!r}')
    p.write_text(data.replace(a,b))

patch('raymaps.metal','device const HitBatch *batches;','device const HitBatch *batches; device const uint *lampOwners;')
with (engine/'raymaps.metal').open('a') as f:
    f.write(r"""
#ifdef LIVE
// Only one outward crossing of a backlit enclosing instance can transmit.
// The six probes nominate an instance. Every direct ray checks its own exit.
bool outward(MaskGeometry g,uint id,uint geom,uint prim,float2 uv,float3 w){
    device const HitBatch &b=g.batches[g.starts[id]+geom];
    if(!any(b.d.backlight.xyz>0))return false;
    uint j=b.first+3*prim;
    float3 n=float3(g.v[g.ix[j]].n)*(1-uv.x-uv.y)
            +float3(g.v[g.ix[j+1]].n)*uv.x+float3(g.v[g.ix[j+2]].n)*uv.y;
    return dot(placedNormal(n,b.d),w)>0;
}
kernel void enclosures(constant Frame &a [[buffer(0)]],instance_acceleration_structure scene [[buffer(1)]],
 device const Vertex *v [[buffer(2)]],device const uint *ix [[buffer(3)]],
 device const uint *starts [[buffer(4)]],device const HitBatch *batches [[buffer(5)]],
 device uint *lampOwners [[buffer(6)]],uint i [[thread_position_in_grid]]){
    lampOwners[i]=0;
    if(a.lampOptions[i].x||a.light[i].w)return;
    MaskGeometry g={v,ix,starts,batches,lampOwners};
    intersector<triangle_data,instancing> nearest;
    nearest.assume_geometry_type(geometry_type::triangle);
    uint votes[6]={};
    for(uint j=0;j<6;j++){
        float3 w=0;w[j%3]=j<3?1:-1;
        auto h=nearest.intersect(ray(a.light[i].xyz,w,.0001f,1e20f),scene,255);
        if(h.type!=intersection_type::none&&outward(g,h.instance_id,h.geometry_id,h.primitive_id,h.triangle_barycentric_coord,w))
            votes[j]=1+h.instance_id;
    }
    for(uint j=0;j<2;j++){
        uint count=0;
        for(uint k=0;k<6;k++)count+=votes[k]==votes[j];
        if(count>=5)lampOwners[i]=votes[j];
    }
}
bool escaped(instance_acceleration_structure scene,MaskGeometry g,float3 lamp,float3 receiver,uint owner){
    float3 d=receiver-lamp;
    float hi=length(d)-.0001f,lo=.0001f;
    float3 w=normalize(d);
    intersector<triangle_data,instancing> nearest;
    nearest.assume_geometry_type(geometry_type::triangle);
    for(uint step=0;step<64;step++){
        if(hi<=lo)return true;
        auto h=nearest.intersect(ray(lamp,w,lo,hi),scene,255);
        if(h.type==intersection_type::none)return true;
        if(covered(g,h.instance_id,h.geometry_id,h.primitive_id,h.triangle_barycentric_coord,h.distance,w,float3(0),float3(0),false)){
            if(owner!=1+h.instance_id||!outward(g,h.instance_id,h.geometry_id,h.primitive_id,h.triangle_barycentric_coord,w))return false;
            owner=0;
        }
        lo=as_type<float>(as_type<uint>(h.distance)+1u);
    }
    return false;
}
#endif
""")
m='world.metal'
patch(m,'if(!a.lampOptions[i].x)vis=1;', 'if(masks.lampOwners[i])vis=escaped(scene,masks,a.light[i].xyz,p+.0003f*N,masks.lampOwners[i])?1:0;')
patch(m,'if(a.lampOptions[i].x&&acceptedDistance','if(masks.lampOwners[i]?!escaped(scene,masks,a.light[i].xyz,v.p+.0003f*w,masks.lampOwners[i]):acceptedDistance')
patch(m,'MaskGeometry masks={vertices,indices,starts,batches};','MaskGeometry masks={vertices,indices,starts,batches,lampOwners};',2)
patch(m,'device const HitBatch *batches SEG_ARG){\n    #ifdef ALPHA_DIRECT','device const HitBatch *batches,device const uint *lampOwners SEG_ARG){\n    #ifdef ALPHA_DIRECT')
patch(m,'field,scene,vertices,indices,starts,batches SEG_PASS);','field,scene,vertices,indices,starts,batches,lampOwners SEG_PASS);')
patch(m,'fragment float4 shade(GradIn','fragment float4 shade(device const uint *lampOwners [[buffer(9)]],GradIn')
patch('live_state.h','void prepareLive(){','''id<MTLComputePipelineState> classify;
    id<MTLBuffer> lampOwners;
    void prepareLive(){
        classify=compute(@"enclosures");
        lampOwners=[dev newBufferWithLength:MAX_LIGHTS*sizeof(unsigned) options:MTLResourceStorageModeShared];
        check(lampOwners!=nil,@"lamp lampOwners");''')
patch('world.mm','if(live&&eye&&!identify){','if(live&&eye&&!identify){\n            [enc setFragmentBuffer:lampOwners offset:0 atIndex:9];')
patch('world.mm','if(rayMaps)traceFaces(cb);','''if(live){
            auto e=[cb computeCommandEncoder];
            [e setComputePipelineState:classify];
            [e setBytes:&a length:sizeof(a) atIndex:0];
            [e setAccelerationStructure:rays.top atBufferIndex:1];
            [e setBuffer:vertices offset:0 atIndex:2];[e setBuffer:indices offset:0 atIndex:3];
            [e setBuffer:hits.starts offset:0 atIndex:4];[e setBuffer:hits.records offset:0 atIndex:5];
            [e setBuffer:lampOwners offset:0 atIndex:6];
            for(id<MTLAccelerationStructure> tree in rays.groups)[e useResource:tree usage:MTLResourceUsageRead];
            [e dispatchThreads:MTLSizeMake(a.lightCount,1,1) threadsPerThreadgroup:MTLSizeMake(a.lightCount,1,1)];
            [e endEncoding];
        }
        if(rayMaps)traceFaces(cb);''')
