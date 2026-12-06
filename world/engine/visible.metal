// Included only for the optional ray tiers. All triangles block these queries,
// including masked leaves. Raster primary and donor hits retain alpha testing.
#include <metal_raytracing>
using namespace raytracing;
bool clearPath(instance_acceleration_structure scene,float3 p,float3 w,float limit) {
    if(limit<=0.0002f)return true;
    ray r(p,w,0.0001f,limit);
    intersector<triangle_data,instancing> tracer;
    tracer.assume_geometry_type(geometry_type::triangle);
    tracer.accept_any_intersection(true);
    return tracer.intersect(r,scene,255).type==intersection_type::none;
}
kernel void visibleTransfer(uint3 g [[thread_position_in_grid]],constant Frame &a [[buffer(0)]],
 device const Donor *src [[buffer(1)]],instance_acceleration_structure scene [[buffer(2)]],
 array<texture3d<half,access::write>,6> field [[texture(0)]]) {
    float3 p=a.lo.xyz+a.extent.xyz*(float3(g)/float(GRID-1));
    float3 sum[6]={};
    float sky[6]={},weight[6]={};
    float soft=length_squared(a.extent.xyz/float(GRID-1))*0.25f;
    for(uint i=0;i<uint(a.lightCount*PER_LIGHT);i++){
        float3 d=src[i].p.xyz-p;
        float r2=max(dot(d,d),1e-7f);
        float3 w=d*rsqrt(r2);
        float facing=-dot(src[i].n.xyz,w);
        if(facing<=0||!any(src[i].flux.rgb>0))continue;
        if(!clearPath(scene,p,w,sqrt(r2)-0.001f))continue;
        float3 e=src[i].flux.rgb*(facing*invPi/(r2+soft));
        for(uint k=0;k<3;k++)sum[2*k+uint(w[k]<0)]+=e*abs(w[k]);
    }
    // Equal-area spherical Fibonacci directions, normalized per axial cosine.
    for(uint i=0;i<48;i++){
        float z=1-(2*i+1.0f)/48.0f,r=sqrt(1-z*z),phi=2.39996323f*i;
        float3 w=float3(r*cos(phi),r*sin(phi),z);
        float open=clearPath(scene,p,w,1e20f)?1.0f:0.0f;
        for(uint k=0;k<3;k++){
            uint j=2*k+uint(w[k]<0);
            weight[j]+=abs(w[k]);sky[j]+=abs(w[k])*open;
        }
    }
    for(uint k=0;k<6;k++)field[k].write(half4(half3(sum[k]),half(sky[k]/weight[k])),g);
}

// Propagate one more diffuse term from the first field. The two point maps
// sample overlapping surfaces. Approximate each site's represented area by
// reciprocal total sample density on the same physical side. A competing
// light contributes density only if a fresh segment is clear.
kernel void relay(uint i [[thread_position_in_grid]],constant Frame &a [[buffer(0)]],
 device Donor *src [[buffer(1)]],instance_acceleration_structure scene [[buffer(2)]],
 array<texture3d<half>,6> field [[texture(0)]]) {
    Donor s=src[i];
    if(!any(s.rho.rgb>0))return;
    float3 p=s.p.xyz,N=s.n.xyz;
    float density=0;
    for(uint j=0;j<uint(a.lightCount);j++){
        float3 d=a.light[j].xyz-p;
        float r2=max(1e-7f,dot(d,d));
        float3 w=d*rsqrt(r2);
        float cosine=dot(N,w);
        if(cosine<=0)continue;
        if(j!=i/(6*SIDE*SIDE)&&!clearPath(scene,p+0.0003f*N,w,sqrt(r2)-0.0004f))continue;
        float major=max(abs(w.x),max(abs(w.y),abs(w.z)));
        float omega=4.0f*major*major*major/(SIDE*SIDE);
        density+=cosine/(r2*omega);
    }
    if(density<=0)return;
    float3 g=(p-a.lo.xyz)/a.extent.xyz*float(GRID-1)+0.75f*normalize(N/a.extent.xyz);
    float3 uvw=(g+0.5f)/float(GRID);
    float3 incoming=0;
    for(uint k=0;k<3;k++){
        float4 value=float4(field[2*k+uint(N[k]<0)].sample(grid,uvw));
        incoming+=N[k]*N[k]*(value.rgb+a.ambient.rgb*value.a);
    }
    // Bound the grazing approximation by one sixth of the enclosing box area.
    float3 h=a.extent.xyz;
    float area=min(1/density,(h.x*h.y+h.y*h.z+h.z*h.x)/3);
    src[i].flux=float4(s.flux.rgb+s.rho.rgb*incoming*area,0);
}
