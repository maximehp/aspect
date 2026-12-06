#include <metal_stdlib>
using namespace metal;
#include "shared.h"
struct Vertex { packed_float3 p,n; packed_float2 uv; };
#ifdef LIVE
#include "aspect_skin.metal"
#endif
float3 placedPoint(float3 p,constant Draw &b){
#ifdef PLACED
    return (b.placement*float4(p,1)).xyz;
#else
    return p;
#endif
}
float3 placedNormal(float3 n,constant Draw &b){
#ifdef PLACED
    return normalize(b.normals*n);
#else
    return n;
#endif
}
float3 placedNormal(float3 n,device const Draw &b){
#ifdef PLACED
    return normalize(b.normals*n);
#else
    return n;
#endif
}
float3 placedEdge(float3 v,device const Draw &b){
#ifdef PLACED
    return (b.placement*float4(v,0)).xyz;
#else
    return v;
#endif
}
struct V { float4 clip [[position]]; float3 p,n; float2 uv;
#ifdef LIVE
    float3 localPoint,localNormal;
#endif
};
#ifdef LIVE
// Fitted ACES RRT+ODT response (Stephen Hill, TheRealMJP/BakingLab).
// Coefficients and white normalization documented in LIVE.md.
float3 film(float3 v){
    return (v*(v+.0245786f)-.000090537f)/(v*(.983729f*v+.432951f)+.238081f);
}
float3 displayRGB(float3 L,constant Frame &a){
    L=max(L,0.0f);
    if(a.tone.w){
        L*=a.tone.y;
        if(a.tone.x==3){
            float3 x=1.8f*float3(dot(L,float3(.59719,.35458,.04823)),
                dot(L,float3(.076,.90834,.01566)),dot(L,float3(.0284,.13383,.83777)));
            float3 v=film(x);
            L=float3(dot(v,float3(1.60475,-.53108,-.07367)),
                dot(v,float3(-.10208,1.10813,-.00605)),dot(v,float3(-.00327,-.07276,1.07602)))
                /max(film(float3(1.8f*a.tone.z)),1e-5f);
        }
        L=max(L*a.grade.x,0.0f);
        L=select(12.92f*L,1.055f*pow(L,1.0f/2.4f)-.055f,L>.0031308f);
        L=mix(float3(.5),L,a.grade.y);
        return saturate(mix(float3(dot(L,float3(1.f/3))),L,a.grade.z));
    }
    if(a.projection.w>0){
        L=saturate(L);
        return select(12.92f*L,1.055f*pow(L,1.0f/2.4f)-.055f,L>.0031308f);
    }
    float3 x=pow(1.65f*L,float3(1.24f));
    return pow(x/(.74f+x),float3(1.0f/2.2f));
}
float3 air(float3 L,float3 p,constant Frame &a){
    float optical=max(length(a.eye.xyz-p)*a.fog.w,(a.fogOptions.x-p.y)*a.fogOptions.y);
    return mix(L,a.fog.rgb,1-exp(-max(optical,0.0f)));
}
float3 environment(float3 w,constant Frame &a){
    if(!a.sky.x)return a.background.rgb;
    bool up=w.y>=0;
    float t=pow(saturate(1-abs(w.y)),.6f/max(up?a.sky.y:a.sky.z,.00001f));
    return mix(up?a.zenith.rgb:a.nadir.rgb,up?a.horizon.rgb:a.groundHorizon.rgb,t);
}
vertex float4 skyVertex(uint i [[vertex_id]]){
    return float4(i==1?3:-1,i==2?3:-1,0,1);
}
fragment float4 skyPixel(float4 pixel [[position]],constant Frame &a [[buffer(1)]]){
    float2 q=pixel.xy*float2(2.0f/3840,-2.0f/2160)+float2(-1,1);
    float3 w=a.projection.z?a.forward.xyz:normalize(a.forward.xyz+q.x*a.right.xyz+q.y*a.up.xyz);
    float3 L=environment(w,a);
    if(a.fog.w>0)L=mix(L,a.fog.rgb,a.fogOptions.z);
    return float4(displayRGB(L,a),1);
}
float3 weightsFor(float3 n,float power){
    float3 w=pow(abs(normalize(n)),power);
    return w/max(w.x+w.y+w.z,1e-20f);
}
float attenuation(float r,float limit){
    if(limit<=0)return 1;
    float q=r/limit;
    float s=saturate(1-q*q*q*q);return s*s;
}
float lampWeight(constant Frame &a,uint i,float r,float3 outgoing){
    float4 opt=a.lampOptions[i];
    float k=attenuation(r,opt.y);
    if(opt.w>0){
        float u=(1-dot(a.cone[i].xyz,outgoing))/max(1-a.cone[i].w,1e-7f);
        k*=1-pow(clamp(u,1e-4f,1.f),opt.w);
    }
    if(k>0&&opt.z!=2)k*=pow(max(r,1e-4f),2-opt.z);
    return k;
}
#endif
constexpr sampler tex(filter::linear,mip_filter::linear,address::repeat);
constexpr sampler grid(filter::linear,address::clamp_to_edge);
constexpr sampler pcf(filter::linear,address::clamp_to_edge,compare_func::greater_equal);
constant float invPi=0.318309886f;

#ifdef VISIBLE
#include "visible.metal"
#endif

// Face local x,y,z. Texture y increases down.
float3 localDir(float3 d,uint f) {
    switch(f) {
        case 0:return float3(-d.z,d.y,d.x);
        case 1:return float3(d.z,d.y,-d.x);
        case 2:return float3(d.x,-d.z,d.y);
        case 3:return float3(d.x,d.z,-d.y);
        case 4:return d;
        default:return float3(-d.x,d.y,-d.z);
    }
}
float3 worldDir(float2 xy,uint f) {
    float x=xy.x,y=xy.y;
    switch(f) {
        case 0:return float3(1,y,-x);
        case 1:return float3(-1,y,x);
        case 2:return float3(x,1,-y);
        case 3:return float3(x,-1,y);
        case 4:return float3(x,y,1);
        default:return float3(-x,y,-1);
    }
}
vertex V project(uint i [[vertex_id]],device const Vertex *v [[buffer(0)]],
 constant Frame &a [[buffer(1)]],constant Draw &b [[buffer(2)]],constant int &face [[buffer(3)]]) {
    float3 p=placedPoint(float3(v[i].p),b)+b.offset.xyz,d=p-a.eye.xyz;
    float3 q=face<0 ? float3(dot(d,a.right.xyz)/length_squared(a.right.xyz),
        dot(d,a.up.xyz)/length_squared(a.up.xyz),dot(d,a.forward.xyz))
        : localDir(p-a.light[face/6].xyz,face%6);
#ifdef LIVE
    float n=a.projection.x,f=a.projection.y;
    float4 clip=a.projection.z?float4(q.xy,(f-q.z)/(f-n),1):float4(q.xy,n*(f-q.z)/(f-n),q.z);
    return {clip,p,placedNormal(float3(v[i].n),b),float2(v[i].uv),float3(v[i].p),float3(v[i].n)};
#else
    return {float4(q.xy,NEAR_Z,q.z),p,placedNormal(float3(v[i].n),b),float2(v[i].uv)};
#endif
}
// The host supplies only faces intersecting this contiguous triangle range.
// Preserve index order within each layer, including equal-depth candidates.
struct LayerVertex {float4 clip [[position]];float3 p,n;float2 uv;uint layer [[render_target_array_index]];};
vertex LayerVertex projectLayers(uint i [[vertex_id]],uint instance [[instance_id]],
 device const Vertex *v [[buffer(0)]],constant Frame &a [[buffer(1)]],
 constant Draw &b [[buffer(2)]],constant int *faces [[buffer(3)]]){
    uint face=uint(faces[instance]);
    float3 p=placedPoint(float3(v[i].p),b)+b.offset.xyz;
    float3 q=localDir(p-a.light[face/6].xyz,face%6);
    return {float4(q.xy,NEAR_Z,q.z),p,placedNormal(float3(v[i].n),b),float2(v[i].uv),face};
}
constant bool masked [[function_constant(0)]];
inline bool outsideDomain(float2 uv,float innerSquared){
#ifdef ELLIPSES
    if(innerSquared>=0){
        float2 q=2*uv-1;
        float r2=dot(q,q);
        return r2>1||r2<innerSquared;
    }
#endif
    return false;
}
float3 baseColor(V v,constant Draw &b,texture2d<float> t) {
    float4 c=t.sample(tex,v.uv)*b.base;
    if(masked && (outsideDomain(v.uv,b.mrc.w)||c.a<b.mrc.z))discard_fragment();
    return c.rgb;
}
fragment void depthOnly(V v [[stage_in]],constant Draw &b [[buffer(2)]],texture2d<float> t [[texture(0)]]) {
    baseColor(v,b,t);
}
// Reconstruct the signed tangent frame from two corresponding differentials.
// Preserve mirrored UV handedness. Degenerate charts use the smooth normal.
float3 mapped(float3 n,float3 p,float3 q,float2 u,float2 v,float3 rgb,float scale){
    float det=u.x*v.y-u.y*v.x;
    float3 t=(p*v.y-q*u.y)*sign(det),b=(q*u.x-p*v.x)*sign(det);
    t-=n*dot(n,t);
    if(dot(t,t)<1e-24f)return n;
    t=normalize(t);
    float3 y=cross(n,t); y*=sign(dot(y,b));
    float3 h=(2*rgb-1)*float3(scale,scale,1);
#ifdef LIVE
    float2 xy=2*rgb.xy-1;
    h.z=sqrt(saturate(1-dot(xy,xy)));
#endif
    float3 r=t*h.x+y*h.y+n*h.z;
    return dot(r,r)>1e-20f?normalize(r):n;
}
float3 surface(V v,constant Frame &a,constant Draw &b,texture2d<float> normal){
    float3 n=normalize(v.n);
    if(a.features.y*b.optics.w==0)return n;
    return mapped(n,dfdx(v.p),dfdy(v.p),dfdx(v.uv),dfdy(v.uv),normal.sample(tex,v.uv).rgb,b.optics.z);
}
struct Map { half4 albedo [[color(0)]],normal [[color(1)]]; };
fragment Map reflectMap(V v [[stage_in]],constant Frame &a [[buffer(1)]],texture2d<float> normal [[texture(10)]],constant Draw &b [[buffer(2)]],
 texture2d<float> t [[texture(0)]],texture2d<float> mr [[texture(1)]]) {
    float m=b.mrc.x*mr.sample(tex,v.uv).b;
    return {half4(half3(baseColor(v,b,t)*(1-m)*(1-a.features.z*b.optics.x)),1),half4(half3(surface(v,a,b,normal)),0)};
}
// Each quadrature direction carries I*dOmega*diffuse/pi. Projected
// incidence and inverse square cancel in the conversion to intercepted flux.
kernel void collect(uint i [[thread_position_in_grid]],constant Frame &a [[buffer(0)]],
 device Donor *out [[buffer(1)]],depth2d_array<float> z [[texture(0)]],
 texture2d_array<float> c [[texture(1)]],texture2d_array<float> n [[texture(2)]]) {
    uint f=i/(SIDE*SIDE);
    uint2 ij=uint2(i%SIDE,(i/SIDE)%SIDE);
    uint2 pixel=uint2((float2(ij)+0.5f)*float(z.get_width())/SIDE);
    float depth=z.read(pixel,f);
    float2 uv=(float2(pixel)+0.5f)/float(z.get_width());
    float3 d=worldDir(uv*float2(2,-2)+float2(-1,1),f%6);
    float3 N=n.read(pixel,f).xyz;
    if(dot(N,d)>0)N=-N;
    float omega=4.0f/(SIDE*SIDE*pow(length(d),3.0f));
    float3 flux=a.power[f/6].rgb*c.read(pixel,f).rgb*a.tint.rgb*(omega*invPi);
    out[i]={float4(a.light[f/6].xyz+d*(NEAR_Z/max(depth,1e-8f)),1),
            float4(N,0),float4(depth>0?flux:float3(0),0),
            float4(depth>0?c.read(pixel,f).rgb*a.tint.rgb:float3(0),0)};
}
#ifdef PACK_DARK
// One SIMD group owns the short donor list. Read a whole batch before
// scattering left in place. Prefix order preserves the accumulation order.
// Ordinary transfer never consumes rho. Its first spare w stores an exact
// count (at most MAX_LIGHTS * PER_LIGHT) until the next collect overwrites it.
kernel void packLit(constant Frame &a [[buffer(0)]],device Donor *src [[buffer(1)]],
                    uint lane [[thread_index_in_simdgroup]],uint width [[threads_per_simdgroup]]){
    uint n=uint(a.lightCount*PER_LIGHT),base=0;
    for(uint start=0;start<n;start+=width){
        Donor d={};
        if(start+lane<n)d=src[start+lane];
        uint keep=uint(any(d.flux.rgb!=0.f));
        uint offset=simd_prefix_exclusive_sum(keep);
        simdgroup_barrier(mem_flags::mem_device);
        if(keep)src[base+offset]=d;
        base+=simd_sum(keep);
        simdgroup_barrier(mem_flags::mem_device);
    }
    if(!lane&&n)src[0].rho.w=float(base);
}
#endif
// Six cosine receivers share the same donor distance and departure.
// No second-segment occlusion. Finite source regularization limits spikes.
kernel void transfer(uint3 g [[thread_position_in_grid]],constant Frame &a [[buffer(0)]],
 device const Donor *src [[buffer(1)]],array<texture3d<half,access::write>,6> field [[texture(0)]]
#ifdef OPT_ATLAS
 ,texture3d<half,access::write> atlas [[texture(6)]]
#endif
 ) {
    float3 p=a.lo.xyz+a.extent.xyz*(float3(g)/float(GRID-1));
    float3 sum[6]={};
    float soft=length_squared(a.extent.xyz/float(GRID-1))*0.25f;
    uint count=uint(a.lightCount*PER_LIGHT);
#ifdef PACK_DARK
    if(count)count=uint(src[0].rho.w);
#endif
    for(uint i=0;i<count;i++){
#ifdef SKIP_DARK
        // Every lane visits the same donor. Exact black contributes zero to
        // all six receivers at every node. Keep the order of the other terms.
        if(all(src[i].flux.rgb==0.f))continue;
#endif
        float3 d=src[i].p.xyz-p;
        float r2=max(dot(d,d),1e-7f);
        float3 w=d*rsqrt(r2);
        float3 e=src[i].flux.rgb*(max(0.0f,-dot(src[i].n.xyz,w))*invPi/(r2+soft));
        for(uint k=0;k<3;k++){
            sum[2*k]+=e*max(w[k],0.0f);
            sum[2*k+1]+=e*max(-w[k],0.0f);
        }
    }
#ifdef OPT_ATLAS
    // Preserve ordinary fields for all uncompiled readers. Each atlas
    // slab bounds only the other two axes, irrespective of their signs.
    half3 peak=0;
#ifdef ENVELOPE
    for(uint k=0;k<6;k++){
        half3 v=abs(half3(sum[k]));
        peak[k/2]=max(peak[k/2],max(v.x,max(v.y,v.z)));
    }
#endif
    for(uint k=0;k<6;k++)
        atlas.write(half4(half3(sum[k]),max(peak[(k/2+1)%3],peak[(k/2+2)%3])),g+uint3(0,0,k*GRID));
#endif
    half envelope=1;
#ifdef ENVELOPE
    // Same grid, same positive interpolation weights. Carry one shared
    // bound on ALL six directions in each otherwise constant alpha.
    envelope=0;
    for(uint k=0;k<6;k++)envelope=max(envelope,half(max(max(abs(sum[k].x),abs(sum[k].y)),abs(sum[k].z))));
#endif
    for(uint k=0;k<6;k++)field[k].write(half4(half3(sum[k]),envelope),g);
}
float visibility(depth2d_array<float> z,float3 d,uint light,float cosine) {
    float3 h=abs(d);
    uint k=h.x>=max(h.y,h.z)?0:(h.y>=h.z?1:2);
    uint face=2*k+uint(d[k]<0);
    float3 q=localDir(d,face);
    float2 uv=q.xy/q.z*float2(0.5,-0.5)+0.5;
    // Allow up to one texel of receiver slope, capped near grazing.
    float slope=sqrt(saturate(1-cosine*cosine))/max(cosine,0.12f);
    float bias=(0.35f+1.8f*slope)/float(z.get_width());
    return z.sample_compare(pcf,uv,6*light+face,NEAR_Z*(1+bias)/q.z);
}
// For a planar receiver n·x=n·d in light coordinates, reversed depth at
// cube ray r (major component one) is NEAR_Z*(n·r)/(n·d). Compare each
// texel at its own projected depth before bilinear filtering. Use geometric
// derivatives even on normal-mapped triangles. Secondary hits have no quad.
float planeVisibility(depth2d_array<float> z,float3 d,uint light,float cosine,float3 normal){
    float3 h=abs(d);
    uint k=h.x>=max(h.y,h.z)?0:(h.y>=h.z?1:2);
    uint face=2*k+uint(d[k]<0);
    float3 q=localDir(d,face),n=localDir(normal,face);
    float nd=dot(n,q);
    if(nd*nd<=1e-4f*dot(n,n)*dot(q,q)){
        #ifdef RAY_DIRECT
        return -1;
        #else
        return visibility(z,d,light,cosine);
        #endif
    }
    float2 uv=q.xy/q.z*float2(.5f,-.5f)+.5f;
    float size=float(z.get_width());
    float2 texel=uv*size-.5f,base=floor(texel),f=fract(texel);
    float2 low=max(base,0.0f)-texel,high=min(base+1,size-1)-texel;
    float2 slope=(2*NEAR_Z/size)*float2(n.x,-n.y)/nd;
    // Metal gather order is bottom left, bottom right, top right, top left.
    float4 receiver=(NEAR_Z/q.z)
        +slope.x*float4(low.x,high.x,high.x,low.x)
        +slope.y*float4(high.y,high.y,low.y,low.y);
    float4 depths=z.gather(grid,uv,6*light+face);
    float texelDepth=NEAR_Z/(q.z*size);
    #ifdef RAY_DIRECT
    // Screen for disagreement in coverage or bias sensitivity. Agreement
    // is a heuristic: all four taps can still miss a subtexel blocker.
    if(all(depths<=receiver+.05f*texelDepth))return 1;
    if(all(depths>receiver+2*texelDepth))return 0;
    return -1;
    #else
    float4 lit=select(float4(0),float4(1),receiver+.5f*texelDepth>=depths);
    return mix(mix(lit.w,lit.z,f.x),mix(lit.x,lit.y,f.x),f.y);
    #endif
}
// Metal 3 argument-buffer layout. Matches HitBatch on the host.
struct HitBatch {
    Draw d;
    uint first,pad;
    texture2d<float> base,mr,em,normal;
};
#ifdef MAP_QUERIES
#include "raymaps.metal"
#endif
// Only alpha-aware direct rays need material bindings passed down the
// shading call chain. Keep the conventional specializations independent.
#ifdef ALPHA_DIRECT
#define MASK_ARG ,MaskGeometry masks
#define MASK_PASS ,masks
#else
#define MASK_ARG
#define MASK_PASS
#endif
#ifdef TURNS
#include "turned.metal"
#endif
struct Landing {
#if SOURCE_METHOD>=40
    uint receiver;
    float2 receiverBC;
#endif
#ifdef GLASS_INTERFACES
    float3 wall,tint;
    float glassWeight;
#ifdef GLASS_FAMILY
    uint chart;
    float3 shift;
#endif
#endif
#ifdef SURFACE_BOUNCE
    float3 facing;
#ifdef RETURN_CONTROL
    uint cutFirst;
    float3 cutOffset;
#endif
#endif
#if defined(WEIGHTED) || (defined(BEAM_RESIDUAL) && defined(BEAM_CHECK))
    uint3 owner;
#endif
    float3 p,n,rho,em,f0;float rough,transmission,ior;bool hit,back;};
#ifdef GLASS_FAMILY
#include "glass_family.metal"
#endif
#ifdef ORDERED_LANDINGS
// Rank only exact hardware-distance ties. A residual measured at the
// common ray point retains depth information lost on rounding t. This is
// a local float refinement, not an exact intersection predicate.
inline float depthResidual(float3 rayPoint,float3 w,device const Vertex *vertices,
                          device const uint *indices,device const HitBatch &b,uint first){
    float3 v=float3(vertices[indices[first]].p);
    float3 e=placedEdge(float3(vertices[indices[first+1]].p)-v,b.d);
    float3 f=placedEdge(float3(vertices[indices[first+2]].p)-v,b.d);
#ifdef PLACED
    v=(b.d.placement*float4(v,1)).xyz;
#endif
    float3 n=cross(e,f);
    float den=dot(n,w);
    float dt=den!=0?dot(n,(v+b.d.offset.xyz)-rayPoint)/den:0;
    return isfinite(dt)?dt:0;
}
#endif
#ifdef QUERY_LANDINGS
struct Candidate {uint instance_id,geometry_id,primitive_id;float distance;float2 triangle_barycentric_coord;};
inline bool coversLanding(Candidate c,device const Vertex *vertices,device const uint *indices,
                          device const uint *starts,device const HitBatch *batches){
    device const HitBatch &b=batches[starts[c.instance_id]+c.geometry_id];
    if(b.d.mrc.z>=0){
        uint j=b.first+3*c.primitive_id;
        float2 bc=c.triangle_barycentric_coord;
        float3 weights=float3(1-bc.x-bc.y,bc);
        float2 uv=0;
        for(uint k=0;k<3;k++)uv+=weights[k]*float2(vertices[indices[j+k]].uv);
        if(outsideDomain(uv,b.d.mrc.w)||b.d.base.a*b.base.sample(tex,uv,level(0)).a<b.d.mrc.z)return false;
    }
    return true;
}
#endif
Landing land(instance_acceleration_structure scene,float3 origin,float3 w,
 device const Vertex *vertices,device const uint *indices,device const uint *starts,device const HitBatch *batches,constant Frame &a,float limit=1e20f,float begin=.0002f) {
#ifdef QUERY_LANDINGS
#ifdef TURNS
#include "turned_query.metal"
#else
    Candidate h={}; bool found=false;
#if defined(FIRST_LANDINGS) || defined(WINDOW_LANDINGS)
    // Try native closest-hit once. A rejected carrier may coincide with an
    // admitted surface. Query the original interval on rejection.
    intersector<triangle_data,instancing> first;
    first.assume_geometry_type(geometry_type::triangle);
    auto nearest=first.intersect(ray(origin,w,begin,limit),scene,255);
    if(nearest.type==intersection_type::none)return Landing{};
    h={nearest.instance_id,nearest.geometry_id,nearest.primitive_id,nearest.distance,nearest.triangle_barycentric_coord};
    found=coversLanding(h,vertices,indices,starts,batches);
#endif
    float lower=begin,upper=limit;
#if defined(HARDWARE_LANDINGS) && defined(OPAQUE_DONORS)
    // All carriers were checked opaque at import. No coverage callbacks
    // or ordered tie refinement in this native nearest control.
    intersector<triangle_data,instancing> firstOpaque;
    firstOpaque.assume_geometry_type(geometry_type::triangle);
    auto nearestOpaque=firstOpaque.intersect(ray(origin,w,lower,upper),scene,255);
    if(nearestOpaque.type==intersection_type::none)return Landing{};
    h={nearestOpaque.instance_id,nearestOpaque.geometry_id,nearestOpaque.primitive_id,
       nearestOpaque.distance,nearestOpaque.triangle_barycentric_coord};
    found=true;
#elif defined(CONTRACT_LANDINGS) || defined(HARDWARE_LANDINGS)
    // In contracted mode, the nearest admitted hit supplies a closed upper bound. Never use it
    // as an owner. Reopen the interval through that depth, retaining all
    // earlier contacts and reranking equal distances by the ordinary rule.
    // Unlike the narrower window we never move the near plane forward.
    intersection_params seedParams;
    seedParams.assume_geometry_type(geometry_type::triangle);
    intersection_query<triangle_data,instancing> seed;
    seed.reset(ray(origin,w,lower,upper),scene,255,seedParams);
    while(seed.next()){
        Candidate c={seed.get_candidate_instance_id(),seed.get_candidate_geometry_id(),seed.get_candidate_primitive_id(),
                     seed.get_candidate_triangle_distance(),seed.get_candidate_triangle_barycentric_coord()};
        if(coversLanding(c,vertices,indices,starts,batches))seed.commit_triangle_intersection();
    }
    if(seed.get_committed_intersection_type()==intersection_type::none)return Landing{};
#ifdef HARDWARE_LANDINGS
    // Optimized conventional control with unspecified ownership on depth ties.
    h={seed.get_committed_instance_id(),seed.get_committed_geometry_id(),seed.get_committed_primitive_id(),
       seed.get_committed_distance(),seed.get_committed_triangle_barycentric_coord()};
    found=true;
#else
    upper=min(upper,as_type<float>(as_type<uint>(seed.get_committed_distance())+1u));
#endif
#endif
#ifdef LOCAL_LANDINGS
    // A rejected first carrier supplies no useful depth. Find a covered
    // minimum first. Any equally near owner is sufficient for this seed.
    if(!found){
        intersection_params params;
        params.assume_geometry_type(geometry_type::triangle);
        params.force_opacity(forced_opacity::non_opaque);
        intersection_query<triangle_data,instancing> seed;
        seed.reset(ray(origin,w,lower,upper),scene,255,params);
        while(seed.next()){
            Candidate c={seed.get_candidate_instance_id(),seed.get_candidate_geometry_id(),seed.get_candidate_primitive_id(),
                         seed.get_candidate_triangle_distance(),seed.get_candidate_triangle_barycentric_coord()};
#ifndef OPAQUE_DONORS
            if(!coversLanding(c,vertices,indices,starts,batches))continue;
#endif
            seed.commit_triangle_intersection();
            if(!found||c.distance<h.distance){found=true;h=c;}
        }
        if(!found)return Landing{};
    }
    // Anchor all residuals at one ray point. Pair-dependent anchors could
    // make the reduction depend on traversal order. Eight ULPs is empirical.
    bool localOrder=isfinite(h.distance)&&h.distance>=lower&&h.distance<=upper;
    float3 anchor=fma(w,float3(h.distance),origin);
#endif
#ifdef WINDOW_LANDINGS
    // With a covered native minimum, only contacts rounding to that same
    // depth can change the ordered answer. Keep the seed and reopen an
    // outward-padded interval without committing (even for opaque hits).
    // This assumes consistent distances and candidate enumeration across
    // Metal traversal modes. See compiler/SELECTIVE.md for the replay gate.
    if(found&&isfinite(h.distance)&&h.distance>=lower&&h.distance<=upper){
        uint bits=as_type<uint>(h.distance);
#ifdef LOCAL_LANDINGS
        lower=max(lower,as_type<float>(bits-9u));
        upper=min(upper,as_type<float>(bits+9u));
#else
#ifndef CEILING_LANDINGS
        lower=max(lower,as_type<float>(bits-1u));
#endif
        upper=min(upper,as_type<float>(bits+1u));
#endif
    }else found=false;
    {
#else
    if(!found){
#endif
        intersection_params params;
        params.assume_geometry_type(geometry_type::triangle);
        params.force_opacity(forced_opacity::non_opaque);
        intersection_query<triangle_data,instancing> q;
        q.reset(ray(origin,w,lower,upper),scene,255,params);
        while(q.next()){
            Candidate c={q.get_candidate_instance_id(),q.get_candidate_geometry_id(),q.get_candidate_primitive_id(),
                         q.get_candidate_triangle_distance(),q.get_candidate_triangle_barycentric_coord()};
#ifdef ORDERED_LANDINGS
            bool refine=found&&c.distance==h.distance;
#ifdef LOCAL_LANDINGS
            refine|=found&&localOrder;
#endif
            if(found&&!refine&&c.distance>h.distance)continue;
#ifdef WINDOW_LANDINGS
            if(found&&c.instance_id==h.instance_id&&c.geometry_id==h.geometry_id&&c.primitive_id==h.primitive_id&&c.distance==h.distance)continue;
#endif
#endif
#ifndef OPAQUE_DONORS
            if(!coversLanding(c,vertices,indices,starts,batches))continue;
#endif
#ifdef ORDERED_LANDINGS
            // Committing can prune an equal-distance candidate. Keep the query
            // open and reduce covered candidates in a traversal-independent order.
            if(refine){
                device const HitBatch &b=batches[starts[c.instance_id]+c.geometry_id];
                device const HitBatch &old=batches[starts[h.instance_id]+h.geometry_id];
                uint j=b.first+3*c.primitive_id,k=old.first+3*h.primitive_id;
                float3 point=fma(w,float3(c.distance),origin);
#ifdef LOCAL_LANDINGS
                if(localOrder)point=anchor;
#endif
                float a=depthResidual(point,w,vertices,indices,b,j);
                float z=depthResidual(point,w,vertices,indices,old,k);
                // Exactly coincident surfaces have no unique physical owner.
                // Prefer the earlier source triangle, then placement and batch.
                if(a>z||(a==z&&(j>k||(j==k&&(c.instance_id>h.instance_id||
                    (c.instance_id==h.instance_id&&c.geometry_id>=h.geometry_id))))))continue;
            }
            h=c;found=true;
#else
            q.commit_triangle_intersection();
            if(!found||c.distance<h.distance){h=c;found=true;}
#endif
        }
    }
#endif
    {
        Landing s={};
        if(!found)return s;
#else
    intersector<triangle_data,instancing> tracer;
    tracer.assume_geometry_type(geometry_type::triangle);
    float minimum=0.0002f;
    for(uint layer=0;;layer++){
        auto h=tracer.intersect(ray(origin,w,minimum,limit),scene,255);
        Landing s={};
        if(h.type==intersection_type::none)return s;
#endif
        device const HitBatch &b=batches[starts[h.instance_id]+h.geometry_id];
        uint j=b.first+3*h.primitive_id;
        float2 uv=0,bc=h.triangle_barycentric_coord;
        float3 weights=float3(1-bc.x-bc.y,bc);
#ifdef LIVE
        float3 localP=0,localN=0;
#endif
#ifdef TURNS
        if(curved.t>0){s.n=curved.n;uv=curved.uv;}else
#endif
        for(uint k=0;k<3;k++){
            Vertex v=vertices[indices[j+k]];
#ifdef LIVE
            localP+=weights[k]*float3(v.p);localN+=weights[k]*float3(v.n);
#endif
            s.n+=weights[k]*placedNormal(float3(v.n),b.d);uv+=weights[k]*float2(v.uv);
        }
#ifndef QUERY_LANDINGS
        // Keep the last layer opaque on overflow. Occlusion-only rays still
        // use opaque triangles. One ULP progression cannot resolve exact ties.
        if(b.d.mrc.z>=0 && layer<63 && (outsideDomain(uv,b.d.mrc.w)||b.d.base.a*b.base.sample(tex,uv,level(0)).a<b.d.mrc.z)){
            minimum=as_type<float>(as_type<uint>(h.distance)+1u);
            if(minimum>=limit)return Landing{};
            continue;
        }
#endif
#if defined(WEIGHTED) || (defined(BEAM_RESIDUAL) && defined(BEAM_CHECK))
        s.owner=uint3(h.instance_id,h.geometry_id,h.primitive_id);
#endif
#if SOURCE_METHOD>=40
        s.receiver=j/3+1;s.receiverBC=bc;
#endif
        s.hit=true;s.p=origin+w*h.distance;s.n=normalize(s.n);
#ifdef SURFACE_BOUNCE
        float3 x0=float3(vertices[indices[j]].p);
        float3 face=cross(float3(vertices[indices[j+1]].p)-x0,float3(vertices[indices[j+2]].p)-x0);
        s.facing=dot(face,w)>0?-face:face;
#ifdef RETURN_CONTROL
        s.cutFirst=j;s.cutOffset=b.d.offset.xyz;
#endif
#endif
        s.back=dot(s.n,w)>0;
#ifdef GLASS_PLAIN
        if(b.d.offset.w>0){
            float3 x=float3(vertices[indices[j]].p);
            s.wall=normalize(cross(float3(vertices[indices[j+1]].p)-x,float3(vertices[indices[j+2]].p)-x));
            if(s.back)s.n=-s.n;
            s.tint=b.d.base.rgb*a.tint.rgb;s.glassWeight=s.transmission=1;
            s.f0=.04f;s.ior=b.d.optics.y;s.rough=clamp(b.d.mrc.y,.065f,1.f);s.em=b.d.emission.rgb;
#ifdef GLASS_FAMILY
            s.chart=b.d.offset.w>1?1+j/3:0;s.shift=b.d.offset.xyz;
#endif
            return s;
        }
#endif
        if(a.features.y*b.d.optics.w>0){
            Vertex x=vertices[indices[j]],y=vertices[indices[j+1]],z=vertices[indices[j+2]];
            s.n=mapped(s.n,placedEdge(float3(y.p)-float3(x.p),b.d),placedEdge(float3(z.p)-float3(x.p),b.d),
                float2(y.uv)-float2(x.uv),float2(z.uv)-float2(x.uv),b.normal.sample(tex,uv,level(0)).rgb,b.d.optics.z);
        }
        if(dot(s.n,w)>0)s.n=-s.n;
        float m=saturate(b.d.mrc.x*b.mr.sample(tex,uv,level(0)).b);
        float3 texel=b.base.sample(tex,uv,level(0)).rgb;
#ifdef LIVE
        if(b.d.mappingScale.w>0){
            float3 q=(localP*b.d.mappingScale.xyz+b.d.mappingOffset.xyz)*float3(1,-1,1);
            float3 w=weightsFor(localN,b.d.mappingScale.w);
            texel=w.x*b.base.sample(tex,float2(-q.z,q.y),level(0)).rgb+
                w.y*b.base.sample(tex,q.xz,level(0)).rgb+w.z*b.base.sample(tex,q.xy,level(0)).rgb;
        }
#endif
        float3 c=b.d.base.rgb*a.tint.rgb*texel;
        s.transmission=a.features.z*b.d.optics.x;
#ifdef GLASS_INTERFACES
        if(s.transmission>0){
            float3 v0=float3(vertices[indices[j]].p);
            s.wall=normalize(cross(float3(vertices[indices[j+1]].p)-v0,
                                   float3(vertices[indices[j+2]].p)-v0));
            s.tint=c;s.glassWeight=s.transmission*(1-m);
        }
#endif
        s.ior=b.d.optics.y;
        s.rough=clamp(b.d.mrc.y*b.mr.sample(tex,uv,level(0)).g,0.065f,1.0f);
        s.f0=mix(float3(0.04f),c,m);
        s.rho=c*(1-m)*0.96f*(1-s.transmission);
        s.em=b.d.emission.rgb*b.em.sample(tex,uv,level(0)).rgb;
        return s;
    }
}
#ifdef WEIGHTED
// One SIMD group reduces a probe. Optionally transpose the expensive first
// dispatch so neighboring origins trace the same direction across a group.
struct AngularCell {float4 direction,weight,interior;};
struct IncidentSample {
    packed_float3 L,rho,em;
    packed_uint3 owner;
    uint lit,hit;
};
static_assert(sizeof(IncidentSample)==56,"host angular scratch stride");
inline IncidentSample incident(float3 p,float3 w,constant Frame &a,
 instance_acceleration_structure scene,device const Vertex *vertices,device const uint *indices,
 device const uint *starts,device const HitBatch *batches
#ifdef WEIGHTED_COUNTS
 ,device atomic_uint *counts
#endif
 ){
    Landing h=land(scene,p,w,vertices,indices,starts,batches,a);
    float3 L=a.ambient.rgb;uint lit=0;
    if(h.hit){
        L=h.em;
        for(int j=0;j<a.lightCount;j++){
            float3 q=a.light[j].xyz-h.p;
            float d=length(q);
            if(d<=.0006f)continue;
            float3 v=q/d;
            float nl=dot(h.n,v);
            if(nl<=0)continue;
            float3 o=h.p+.0003f*v;
#ifdef WEIGHTED_ANY
            // A lamp link only consumes existence. On a rejected mask keep
            // the original interval, including all coincident candidates.
            ray r(o,v,.0002f,d-.0004f);
            intersector<triangle_data,instancing> anyHit;
            anyHit.assume_geometry_type(geometry_type::triangle);
            anyHit.accept_any_intersection(true);
            auto t=anyHit.intersect(r,scene,255);
            bool blocked=t.type!=intersection_type::none;
            if(blocked&&!coversLanding(Candidate{t.instance_id,t.geometry_id,t.primitive_id,
                       t.distance,t.triangle_barycentric_coord},vertices,indices,starts,batches)){
                blocked=false;
                intersection_params params;
                params.assume_geometry_type(geometry_type::triangle);
                params.force_opacity(forced_opacity::non_opaque);
                intersection_query<triangle_data,instancing> scan;
                scan.reset(r,scene,255,params);
                while(scan.next()){
                    Candidate c={scan.get_candidate_instance_id(),scan.get_candidate_geometry_id(),
                        scan.get_candidate_primitive_id(),scan.get_candidate_triangle_distance(),
                        scan.get_candidate_triangle_barycentric_coord()};
                    if(coversLanding(c,vertices,indices,starts,batches)){blocked=true;break;}
                }
            }
#ifdef WEIGHTED_COUNTS
            bool reference=land(scene,o,v,vertices,indices,starts,batches,a,d-.0004f).hit;
            atomic_fetch_add_explicit(counts+8,1,memory_order_relaxed);
            if(reference!=blocked)atomic_fetch_add_explicit(counts+9,1,memory_order_relaxed);
#endif
#else
            bool blocked=land(scene,o,v,vertices,indices,starts,batches,a,d-.0004f).hit;
#endif
            if(!blocked){lit|=1u<<uint(j);L+=h.rho*a.power[j].rgb*(nl*invPi/(d*d));}
        }
    }
    return IncidentSample{packed_float3(L),packed_float3(h.rho),packed_float3(h.em),
                          packed_uint3(h.owner),lit,uint(h.hit)};
}
#ifdef WEIGHTED_WAVES
// Block the transpose in consecutive 32-probe groups. Producer writes
// consecutive lanes. Each consumer reads a strided 32-direction strip.
inline uint sampleIndex(uint probe,uint i){
    return ((probe/32)*(6*ANGULAR_SIDE*ANGULAR_SIDE)+i)*32+probe%32;
}
kernel void angularWaves(uint2 id [[thread_position_in_grid]],
 constant Frame &a [[buffer(0)]],instance_acceleration_structure scene [[buffer(2)]],
 device const AngularCell *table [[buffer(3)]],
#ifdef WEIGHTED_COUNTS
 device atomic_uint *counts [[buffer(4)]],
#endif
 device const Vertex *vertices [[buffer(5)]],device const uint *indices [[buffer(6)]],
 device const uint *starts [[buffer(7)]],device const HitBatch *batches [[buffer(8)]],
 device IncidentSample *samples [[buffer(9)]]){
    uint3 g=uint3(id.x%GRID,(id.x/GRID)%GRID,id.x/(GRID*GRID));
    float3 p=a.lo.xyz+a.extent.xyz*(float3(g)/float(GRID-1));
    samples[sampleIndex(id.x,id.y)]=incident(p,table[id.y].direction.xyz,a,scene,vertices,indices,starts,batches
#ifdef WEIGHTED_COUNTS
        ,counts
#endif
    );
}
#endif
kernel void weightedIncident(uint3 g [[threadgroup_position_in_grid]],uint lane [[thread_index_in_simdgroup]],
 constant Frame &a [[buffer(0)]],instance_acceleration_structure scene [[buffer(2)]],
 device const AngularCell *table [[buffer(3)]],
#ifdef WEIGHTED_COUNTS
 device atomic_uint *counts [[buffer(4)]],
#endif
 device const Vertex *vertices [[buffer(5)]],device const uint *indices [[buffer(6)]],
 device const uint *starts [[buffer(7)]],device const HitBatch *batches [[buffer(8)]],
#ifdef WEIGHTED_WAVES
 device const IncidentSample *samples [[buffer(9)]],
#endif
 array<texture3d<half,access::write>,6> out [[texture(0)]]) {
    float3 p=a.lo.xyz+a.extent.xyz*(float3(g)/float(GRID-1));
    float3 sum[6]={};
    for(uint i=lane;i<6*ANGULAR_SIDE*ANGULAR_SIDE;i+=32){
        AngularCell cell=table[i];
        float3 w=cell.direction.xyz;
#ifdef WEIGHTED_WAVES
        IncidentSample observed=samples[sampleIndex(g.x+GRID*(g.y+GRID*g.z),i)];
#else
        IncidentSample observed=incident(p,w,a,scene,vertices,indices,starts,batches
#ifdef WEIGHTED_COUNTS
            ,counts
#endif
        );
#endif
        Landing h={};h.hit=bool(observed.hit);h.owner=observed.owner;h.rho=observed.rho;h.em=observed.em;
        float3 L=observed.L;uint lit=observed.lit;
        // Limit the within-cell linear response to neighboring slopes of
        // the same sampled owner. Never reconstruct through a known jump.
        uint x=i%ANGULAR_SIDE;
        ushort prev=ushort((lane+31)%32),next=ushort((lane+1)%32);
        float3 s=0;
#if WEIGHTED != 3
        uint3 before=simd_shuffle(h.owner,prev),after=simd_shuffle(h.owner,next);
        float3 l=L-simd_shuffle(L,prev),r=simd_shuffle(L,next)-L;
        uint leftLit=simd_shuffle(lit,prev),rightLit=simd_shuffle(lit,next);
        float3 leftRho=simd_shuffle(h.rho,prev),rightRho=simd_shuffle(h.rho,next);
        float3 leftEm=simd_shuffle(h.em,prev),rightEm=simd_shuffle(h.em,next);
        if(h.hit&&x>0&&x+1<ANGULAR_SIDE&&all(h.owner==before)&&all(h.owner==after)
           &&lit==leftLit&&lit==rightLit&&all(leftRho==h.rho)&&all(rightRho==h.rho)
           &&all(leftEm==h.em)&&all(rightEm==h.em))
            s=select(float3(0),sign(l)*min(abs(l),abs(r)),l*r>0);
#endif
        float3 jump=L;
#if WEIGHTED == 2 || WEIGHTED == 4
        // Discrete integration by parts per half-row. Prefix weight resets
        // at the octant boundary. Interior derivative survives cancellation.
        float3 right=simd_shuffle(L-.5f*s,next);
        jump=L+.5f*s;
        if((x+1)%(ANGULAR_SIDE/2))jump-=right;
#endif
#ifdef WEIGHTED_COUNTS
        if(h.hit)atomic_fetch_add_explicit(counts,1,memory_order_relaxed);
        if(any(jump!=0))atomic_fetch_add_explicit(counts+1,1,memory_order_relaxed);
        if(any(s!=0))atomic_fetch_add_explicit(counts+2,1,memory_order_relaxed);
        if(any(L!=0))atomic_fetch_add_explicit(counts+3,1,memory_order_relaxed);
#endif
#if WEIGHTED == 4
        if(all(jump==0)&&all(s==0))continue;
#endif
        for(uint k=0;k<3;k++){
            uint j=2*k+uint(w[k]<0);
            sum[j]+=cell.weight[k]*jump+cell.interior[k]*s;
        }
    }
    uint links=0;
#ifdef WEIGHTED_LINKS
    // Visibility between probe centers only. One bit per neighbor including
    // self. Store three exactly representable groups of nine bits.
    int3 delta=int3(lane%3,(lane/3)%3,lane/9)-1;
    int3 target=int3(g)+delta;
    if(lane==13)links=1u<<13;
    else if(lane<27&&all(target>=0)&&all(target<GRID)){
        float3 d=float3(delta)*a.extent.xyz/float(GRID-1);
        float len=length(d);
        if(len>.0004f&&!land(scene,p,d/len,vertices,indices,starts,batches,a,len-.0002f).hit)links=1u<<lane;
    }
    links=simd_or(links);
#endif
    for(uint k=0;k<6;k++){
        float3 result=simd_sum(sum[k]);
        if(lane==0)out[k].write(half4(half3(result),half((links>>(9*(k%3)))&511u)),g);
    }
}
#endif

#ifdef BEAM_SIDE
#include "beams.metal"
#endif
// Resolve only the directions consumed by transfer. Match the map texel
// centers, near plane and angular weights. The landing uses level zero and
// float albedo instead of mipmapped UNORM, so this is a separate estimator.
kernel void traceDonors(uint i [[thread_position_in_grid]],constant Frame &a [[buffer(0)]],
 device Donor *out [[buffer(1)]],instance_acceleration_structure scene [[buffer(2)]],
 device const Vertex *vertices [[buffer(5)]],device const uint *indices [[buffer(6)]],
 device const uint *starts [[buffer(7)]],device const HitBatch *batches [[buffer(8)]]
#ifdef BEAM_RESIDUAL
 ,device const uint *atlas [[buffer(14)]]
#ifdef BEAM_CHECK
 ,device atomic_uint *counts [[buffer(15)]]
#endif
#endif
){
    uint f=i/(SIDE*SIDE);
    uint2 ij=uint2(i%SIDE,(i/SIDE)%SIDE);
    float size=float(a.shadowSize);
    float2 uv=(floor((float2(ij)+0.5f)*size/SIDE)+0.5f)/size;
    float3 d=worldDir(uv*float2(2,-2)+float2(-1,1),f%6),w=normalize(d);
    float3 origin=a.light[f/6].xyz+d*NEAR_Z-w*0.0002f;
    float omega=4.0f/(SIDE*SIDE*pow(length(d),3.0f));
#ifdef LIVE
    if(a.light[f/6].w){
        // Equal projected areas over the light-facing bounding rectangle.
        w=a.light[f/6].xyz;
        float3 X=normalize(cross(abs(w.y)<.9f?float3(0,1,0):float3(1,0,0),w)),Y=cross(w,X);
        float3 halfExtent=.5f*a.extent.xyz;
        float2 span=float2(dot(abs(X),halfExtent),dot(abs(Y),halfExtent));
        float2 xy=(float2(i%12,(i/12)%8)+.5f)/float2(12,8)*2-1;
        origin=a.lo.xyz+halfExtent-w*(dot(abs(w),halfExtent)+.001f)+X*(span.x*xy.x)+Y*(span.y*xy.y);
        omega=4*span.x*span.y/PER_LIGHT;
    }
#endif
#ifdef BEAM_RESIDUAL
    float2 limits=donorInterval(atlas,f/6,origin-a.light[f/6].xyz,w);
    Landing s=land(scene,origin,w,vertices,indices,starts,batches,a,limits.y,limits.x);
#ifdef BEAM_CHECK
    Landing full=land(scene,origin,w,vertices,indices,starts,batches,a);
    atomic_fetch_add_explicit(counts+16,1,memory_order_relaxed);
    if(limits.x>.0002f||limits.y<1.e20f)atomic_fetch_add_explicit(counts+17,1,memory_order_relaxed);
    if(full.hit!=s.hit||(s.hit&&(any(full.owner!=s.owner)||any(full.p!=s.p)||any(full.n!=s.n)||any(full.rho!=s.rho))))
        atomic_fetch_add_explicit(counts+18,1,memory_order_relaxed);
#endif
#else
    Landing s=land(scene,origin,w,vertices,indices,starts,batches,a);
#endif
#ifdef LIVE
    if(!a.light[f/6].w)omega*=lampWeight(a,f/6,length(s.p-a.light[f/6].xyz),w);
#endif
    float3 rho=s.rho/0.96f,flux=a.power[f/6].rgb*rho*(omega*invPi);
    out[i]={float4(s.p,1),float4(s.n,0),float4(flux,0),float4(rho,0)};
}
float3 landingDirect(Landing s,constant Frame &a,depth2d_array<float> z){
    float3 E=0;
    for(uint i=0;i<uint(a.lightCount);i++){
        float3 d=a.light[i].xyz-s.p;float r2=max(dot(d,d),1e-7f);
        float nl=saturate(dot(s.n,d*rsqrt(r2)));
        if(nl>0)E+=a.power[i].rgb*(nl*invPi*visibility(z,-d,i,nl)/r2);
    }
    return E;
}
float3 readField(float3 p,float3 n,constant Frame &a,array<texture3d<half>,6> field,bool shift){
    float3 g=(p-a.lo.xyz)/a.extent.xyz*float(GRID-1);
    if(shift)g+=0.75f*normalize(n/a.extent.xyz);
    float3 uvw=(g+0.5f)/float(GRID);
    float3 E=0;
    for(uint k=0;k<3;k++)E+=n[k]*n[k]*float3(field[2*k+uint(n[k]<0)].sample(grid,uvw).rgb);
    return E;
}
// At a fresh physical landing, evaluate direct light and the first diffuse
// field. Estimate escaped ambient at that landing with one cosine direction.
kernel void gatherIncident(uint3 g [[thread_position_in_grid]],constant Frame &a [[buffer(0)]],
 instance_acceleration_structure scene [[buffer(2)]],device const Vertex *vertices [[buffer(5)]],
 device const uint *indices [[buffer(6)]],device const uint *starts [[buffer(7)]],device const HitBatch *batches [[buffer(8)]],
 array<texture3d<half>,6> first [[texture(0)]],array<texture3d<half,access::write>,6> out [[texture(6)]],
 depth2d_array<float> z [[texture(12)]]) {
    float3 p=a.lo.xyz+a.extent.xyz*(float3(g)/float(GRID-1));
    float3 sum[6]={};float weight[6]={};
    // Full directional probes (3) trace the same segments without donor transfer.
    bool nearby=a.ambient.w==2, probes=a.ambient.w==3;
    float radius=2*length(a.extent.xyz/float(GRID-1));
    float3 background[6];
    if(nearby)for(uint j=0;j<6;j++)background[j]=float3(first[j].read(g).rgb)+a.ambient.rgb;
    for(uint i=0;i<64;i++){
        float h=1-(2*i+1.0f)/64.0f,r=sqrt(1-h*h),phi=2.39996323f*i;
        float3 w=float3(r*cos(phi),r*sin(phi),h);
        Landing s=land(scene,p,w,vertices,indices,starts,batches,a,nearby?radius:1e20f);
        float3 L=a.ambient.rgb;
        if(s.hit){
            float t=fract((i+0.5f)*0.75487767f),angle=6.2831853f*fract((i+0.5f)*0.56984029f);
            float3 X=normalize(cross(abs(s.n.y)<0.9f?float3(0,1,0):float3(1,0,0),s.n));
            float3 escape=sqrt(t)*(cos(angle)*X+sin(angle)*cross(s.n,X))+sqrt(1-t)*s.n;
            float3 E=landingDirect(s,a,z);
            if(!probes)E+=readField(s.p,s.n,a,first,false);
            if(clearPath(scene,s.p+s.n*.0003f,escape,1e20f))E+=a.ambient.rgb;
            L=s.em+s.rho*E;
        }
        for(uint k=0;k<3;k++){
            uint j=2*k+uint(w[k]<0);
            float blend=s.hit?1-smoothstep(0.25f*radius,radius,length(s.p-p)):0;
            float3 incoming=nearby?mix(background[j],L,blend):L;
            weight[j]+=abs(w[k]);sum[j]+=incoming*abs(w[k]);
        }
    }
    for(uint k=0;k<6;k++)out[k].write(half4(half3(sum[k]/weight[k]),0),g);
}

#ifdef BEAM_SIDE

// collective begin
#ifdef ARC_MODE
#define BEAM_ARG ,thread BeamReader &beams,bool onward
#else
// collective end
#define BEAM_ARG ,BeamReader beams,bool onward
// collective begin
#endif
// collective end
#define PRIMARY_BEAM ,beams,false
#define SECONDARY_BEAM ,beams,true
#define OPT_BEAM_ARG ,instance_acceleration_structure beamScene,BeamReader beams
#define OPT_BEAM_PASS ,scene,beams
#else
#define BEAM_ARG
#define PRIMARY_BEAM
#define SECONDARY_BEAM
#define OPT_BEAM_ARG
#define OPT_BEAM_PASS
#endif
// Direct GGX uses the same correlated Smith term at primary and secondary hits.
#ifdef RASTER_ONLY
#define SHADOW_SCENE int
#else
#define SHADOW_SCENE instance_acceleration_structure
#endif
#ifdef EMITTER_COUNT
#include "finite.metal"
#endif
float3 pointResponse(float3 p,float3 N,float3 V,float3 diffuse,float3 f0,float rough,
 constant Frame &a,depth2d_array<float> z,SHADOW_SCENE scene,float3 plane MASK_ARG BEAM_ARG){
    float nv=max(dot(N,V),0.001f),aa=rough*rough*rough*rough;
    float3 L=0;
    for(uint i=0;i<uint(a.lightCount);i++){
#ifdef EMITTER_COUNT
        if(a.lampOptions[i].w>0){
            L+=sphereResponse(scene,beams,a.features.w>0,i,a.light[i].xyz,a.lampOptions[i].w,a.power[i].rgb,p,N,V,plane,diffuse,f0,aa);
            continue;
        }
#endif
        float3 d=a.light[i].xyz-p;
        float d2=max(dot(d,d),1e-7f);
        float3 w=d*rsqrt(d2);
        float maxT=sqrt(d2)-.0004f,falloff=1;
#ifdef LIVE
        if(a.light[i].w){w=-a.light[i].xyz;d2=1;maxT=1e20f;}
        else falloff=lampWeight(a,i,sqrt(d2),-w);
        if(falloff<=0||all(a.power[i].rgb==0))continue;
#endif
        float nl=saturate(dot(N,w));
        // Reflection stays on the eye side of the triangle even where the
        // shading normal tilts toward a lamp behind it. A zero plane keeps
        // the existing fallback on secondary hits without a geometric normal.
        if(nl<=0||dot(plane,w)*dot(plane,V)<0)continue;
        #ifdef BEAM_SIDE
        float vis=beamVisibility(scene,beams,a,i,p,N,onward);
        #elif defined(PLANE_SHADOW)
        float vis=planeVisibility(z,-d,i,nl,plane);
        #elif defined(RAY_DIRECT)
        float vis=-1;
        #else
        float vis=visibility(z,-d,i,nl);
        #endif
        #ifdef RAY_DIRECT
        #ifdef ALPHA_DIRECT
        #ifdef LIVE
        if(!a.lampOptions[i].x)vis=1;
        #endif
        if(vis<0)vis=acceptedDistance(scene,masks,a.features.w>0,p+.0003f*N,w,.0001f,
            maxT,float3(0),float3(0),false)>0?0.0f:1.0f;
        #else
        if(vis<0)vis=clearPath(scene,p+0.0003f*N,w,sqrt(d2)-0.0004f)?1.0f:0.0f;
        #endif
        #endif
        float3 H=normalize(V+w);
        float nh=saturate(dot(N,H)),vh=saturate(dot(V,H));
        float den=nh*nh*(aa-1)+1;
        float D=aa/max(den*den,1e-12f);
        float G=0.5f/max(nl*sqrt(nv*nv*(1-aa)+aa)+nv*sqrt(nl*nl*(1-aa)+aa),1e-7f);
        float3 F=f0+(1-f0)*pow(1-vh,5.0f);
        L+=a.power[i].rgb*(falloff*nl*vis*invPi/d2)*((1-F)*diffuse+D*G*F);
    }
    return L;
}
#ifdef WEIGHTED_LINKS
float3 linkedField(float3 g,float3 n,constant Frame &a,array<texture3d<half>,6> field){
    int3 anchor=int3(clamp(floor(g+.5f),0.f,float(GRID-1)));
    uint mask=0;
    for(uint k=0;k<3;k++)mask|=uint(field[k].read(uint3(anchor)).a)<<(9*k);
    float3 shifted=clamp(g+.75f*normalize(n/a.extent.xyz),0.f,float(GRID-1));
    int3 lo=int3(shifted);
    float3 t=fract(shifted),sum=0;
    float mass=0;
    for(uint i=0;i<8;i++){
        int3 b=int3(i&1,(i>>1)&1,i>>2),p=lo+b,delta=p-anchor;
        if(any(abs(delta)>1u)||any(p>=GRID))continue;
        int bit=13+delta.x+3*delta.y+9*delta.z;
        if(!(mask&(1u<<bit)))continue;
        float3 wt=select(1-t,t,b>0);
        float q=wt.x*wt.y*wt.z;
        if(q<=0)continue;
        mass+=q;
        for(uint k=0;k<3;k++)
            sum+=q*n[k]*n[k]*float3(field[2*k+uint(n[k]<0)].read(uint3(p)).rgb);
    }
    // No supported link with nonzero weight. Withhold this approximate term.
    return mass>0?sum/mass:float3(0);
}
#endif
#ifdef RECEIVER_LINKS
struct SegmentScene {
    device const Vertex *v;
    device const uint *ix,*starts;
    device const HitBatch *b;
#ifdef WEIGHTED_COUNTS
    device atomic_uint *counts;
#endif
};
#define SEG_ARG ,SegmentScene seg
#define SEG_PASS ,seg
#define FIELD_ARG ,instance_acceleration_structure scene,SegmentScene seg,bool onward
#define FIELD_PASS ,scene,seg,false
#define RETURN_PASS ,scene,seg,true
float3 receiverField(float3 p,float3 g,float3 n,constant Frame &a,array<texture3d<half>,6> field FIELD_ARG){
    float3 shifted=clamp(g+.75f*normalize(n/a.extent.xyz),0.f,float(GRID-1));
    int3 lo=int3(shifted);
    float3 t=fract(shifted),sum=0;
    float mass=0;
    for(uint i=0;i<8;i++){
        int3 b=int3(i&1,(i>>1)&1,i>>2),node=lo+b;
        float3 wt=select(1-t,t,b>0);
        float q=wt.x*wt.y*wt.z;
        if(q<=0||any(node>=GRID))continue;
        float3 d=a.lo.xyz+a.extent.xyz*(float3(node)/float(GRID-1))-p;
        float len=length(d);
        if(len<=.0004f||dot(n,d)<0)continue;
        if(land(scene,p,d/len,seg.v,seg.ix,seg.starts,seg.b,a,len-.0002f).hit)continue;
        mass+=q;
        for(uint k=0;k<3;k++)
            sum+=q*n[k]*n[k]*float3(field[2*k+uint(n[k]<0)].read(uint3(node)).rgb);
    }
#ifdef WEIGHTED_COUNTS
    uint slot=onward?6:4;
    atomic_fetch_add_explicit(seg.counts+slot,1,memory_order_relaxed);
    if(mass<=0)atomic_fetch_add_explicit(seg.counts+slot+1,1,memory_order_relaxed);
#endif
    return mass>0?sum/mass:float3(0);
}
#else
#ifdef BEAM_SIDE
#define SEG_ARG ,BeamReader beams
#define SEG_PASS ,beams
#else
#define SEG_ARG
#define SEG_PASS
#endif
#define FIELD_ARG
#define FIELD_PASS
#define RETURN_PASS
#endif
// RGB stores diffuse irradiance/pi. Alpha stores sky escape, or zero when
// sky was already folded into a gathered field. Never add it twice.
float4 incident(float3 p,float3 n,constant Frame &a,array<texture3d<half>,6> field FIELD_ARG){
    if(a.tint.w<=0)return float4(0,0,0,1);
    float3 g=(p-a.lo.xyz)/a.extent.xyz*float(GRID-1);
#ifdef RECEIVER_LINKS
    return float4(receiverField(p,g,n,a,field,scene,seg,onward),0);
#endif
#ifdef WEIGHTED_LINKS
    return float4(linkedField(g,n,a,field),0);
#endif
    if(a.ambient.w>0||a.traceReturn)g+=0.75f*normalize(n/a.extent.xyz);
    float3 uvw=(g+0.5f)/float(GRID);
    float4 e=0;
    for(uint k=0;k<3;k++)e+=n[k]*n[k]*float4(field[2*k+uint(n[k]<0)].sample(grid,uvw));
#ifdef ENVELOPE
    // Ordinary transfer stored one in every alpha, even for zero flux.
    // Secondary and fallback reads must never interpret the envelope as sky.
    e.a=n.x*n.x+n.y*n.y+n.z*n.z;
#endif
    return e;
}
#ifndef RASTER_ONLY
#ifdef SURFACE_BOUNCE
// Conventional one-bounce reference. Trace at the actual receiver and let
// only the nearest admitted surface donate emission and direct illumination.
// Cosine sampling cancels the receiver cosine/pi. Keep sky escape separate.
// A fixed equal-area disk spiral shares directions across parallel receivers.
// It can create bands and is not an error certificate. No previous image.
float3 cosineDirection(float3 n,float r2,float turn){
    // Stable basis from Duff et al., Building an Orthonormal Basis, Revisited.
    float signZ=copysign(1.f,n.z),k=-1/(signZ+n.z),xy=n.x*n.y*k;
    float3 u=float3(1+signZ*n.x*n.x*k,signZ*xy,-signZ*n.x);
    float3 v=float3(xy,signZ+n.y*n.y*k,-n.y);
    float phi=6.283185307f*turn;
    return normalize(n*sqrt(1-r2)+(u*cos(phi)+v*sin(phi))*sqrt(r2));
}
inline void surfaceSample(float2 uv,float3 p,float3 g,float3 w,constant Frame &a,
                       depth2d_array<float> z,instance_acceleration_structure scene,BeamReader beams,
                       thread float4 &sum,thread Landing &t){
    t=land(scene,p+.0003f*g,w,beams.v,beams.ix,beams.starts,beams.b,a);
    if(!t.hit){sum.a+=1;return;}
#ifdef DONOR_SKY
    // One more independently visibility-tested segment for diffuse sky
    // at this landing. The deterministic coordinates are distinct from
    // the first spiral. Their finite quadrature errors can correlate.
    if(any(t.rho>0)&&any(a.ambient.rgb>0)&&length_squared(t.facing)>0){
        float3 gn=normalize(t.facing);
        float3 sn=dot(gn,t.n)<0?-t.n:t.n;
        float3 sky=cosineDirection(sn,uv.x,uv.y);
#ifdef OPAQUE_DONORS
        bool mask=false;
#else
        bool mask=a.features.w>0;
#endif
        if(dot(gn,sky)>0&&!beamBlocked(scene,beams,ray(t.p+.0003f*gn,sky,.0002f,1e20f),mask))
            sum.rgb+=t.rho*a.ambient.rgb;
    }
#endif
#if SOURCE_METHOD>=40
    beams.domainId=t.receiver?physicalCell(beams,t.receiver-1,t.receiverBC):0;
#endif
    sum.rgb+=t.em+pointResponse(t.p,t.n,-w,t.rho/.96f,t.f0,t.rough,a,z,scene,t.facing SECONDARY_BEAM);
}
inline void surfaceTerm(int i,float3 p,float3 g,float3 w,constant Frame &a,
                       depth2d_array<float> z,instance_acceleration_structure scene,BeamReader beams,
                       thread float4 &sum,thread Landing &t){
    float2 uv=fract(float2(.5f)+float(i+1)*float2(.754877666f,.569840296f));
    surfaceSample(uv,p,g,w,a,z,scene,beams,sum,t);
}
#ifdef RETURN_CONTROL
#include "conditional.metal"
#endif
float4 surfaceIncident(float3 p,float3 n,float3 face,constant Frame &a,
                       depth2d_array<float> z,instance_acceleration_structure scene,BeamReader beams){
    if(a.tint.w<=0)return float4(0,0,0,1);
    float3 g=length_squared(face)>0?normalize(face):n;
    // A smooth normal flipped toward a grazing viewer may point into the
    // physically hidden half-space. Orient launch around the admitted face.
    if(dot(g,n)<0)n=-n;
#ifdef RETURN_CONTROL
    return conditionalReturn(p,n,g,a,z,scene,beams);
#endif
    float4 sum=0;
    #pragma clang loop unroll(disable)
    for(int i=0;i<SURFACE_BOUNCE;i++){
        float r2=(float(i)+.5f)/SURFACE_BOUNCE;
        float3 w=cosineDirection(n,r2,fract((float(i)+.5f)*.618033989f));
        if(dot(g,w)<=0)continue;
        Landing t;
        surfaceTerm(i,p,g,w,a,z,scene,beams,sum,t);
    }
    return sum/float(SURFACE_BOUNCE);
}
#ifdef RETURN_PATCH
#include "family.metal"
#else
#define primaryIncident surfaceIncident
#endif
#endif
float3 secondaryRadiance(Landing s,float3 w,constant Frame &a,depth2d_array<float> z,
 array<texture3d<half>,6> field,instance_acceleration_structure scene MASK_ARG SEG_ARG){
#ifdef LIVE
    if(!s.hit)return environment(w,a);
#else
    if(!s.hit)return a.ambient.rgb;
#endif
#ifdef GLASS_PLAIN
    // Unit transmission has no diffuse receiver. Direct specular remains.
    float4 e=0;
    if(s.glassWeight!=1)e=incident(s.p,s.n,a,field RETURN_PASS);
#elif defined(SURFACE_BOUNCE)
    float4 e=surfaceIncident(s.p,s.n,s.facing,a,z,scene,beams);
#else
    float4 e=incident(s.p,s.n,a,field RETURN_PASS);
#endif
#if SOURCE_METHOD>=40
    beams.domainId=s.receiver?physicalCell(beams,s.receiver-1,s.receiverBC):0;
#endif
    return s.em+s.rho*(e.rgb+a.ambient.rgb*e.a)
        +pointResponse(s.p,s.n,-w,s.rho/0.96f,s.f0,s.rough,a,z,scene,float3(0) MASK_PASS SECONDARY_BEAM);
}
// Sample isotropic GGX visible normals by projecting a spherical cap
// (Dupuy and Benyoub). Work in world coordinates around the receiver normal.
float3 visibleHalf(float3 V,float3 N,float alpha,float2 u){
    float nv=max(0.0f,dot(V,N));
    float3 v=normalize(alpha*V+(1-alpha)*nv*N);
    float z=1-u.x*(1+dot(v,N)),phi=6.283185307f*u.y;
    float3 x=normalize(cross(abs(N.y)<0.9f?float3(0,1,0):float3(1,0,0),N));
    float3 h=v+z*N+sqrt(saturate(1-z*z))*(cos(phi)*x+sin(phi)*cross(N,x));
    return normalize(alpha*h+(1-alpha)*dot(h,N)*N);
}
float3 metalReturn(float3 p,float2 pixel,float3 N,float3 V,float3 c,float rough,
 constant Frame &a,depth2d_array<float> z,array<texture3d<half>,6> field,
 instance_acceleration_structure scene,device const Vertex *vertices,device const uint *indices,
 device const uint *starts,device const HitBatch *batches SEG_ARG){
    #ifdef ALPHA_DIRECT
    MaskGeometry masks={vertices,indices,starts,batches};
    #endif
    float nv=max(dot(N,V),1e-5f),alpha=rough*rough,aa=alpha*alpha;
    float gv=sqrt(nv*nv*(1-aa)+aa);
    // Fixed screen scramble, current rays only. No temporal history.
    float2 seed=fract(float2(52.982f,31.417f)*fract(float2(dot(floor(pixel),float2(.06711056f,.00583715f)),
        dot(floor(pixel),float2(.011713f,.082341f)))));
    float3 sum=0;
    int count=max(1,a.roughSamples);
    for(int i=0;i<count;i++){
        float2 u=float2((i+seed.x)/count,fract(seed.y+0.618033989f*i));
        float3 h=a.roughSamples?visibleHalf(V,N,alpha,u):N;
        float3 w=reflect(-V,h);
        float nl=dot(N,w);
        if(nl<=0)continue;
        float gl=sqrt(nl*nl*(1-aa)+aa);
        // VNDF density cancels D. Correlated Smith G2/G1 remains.
        float weight=a.roughSamples?nl*(nv+gv)/(nl*gv+nv*gl):1;
        float3 F=c+(1-c)*pow(1-saturate(dot(V,h)),5.0f);
        Landing s=land(scene,p+N*.0003f,w,vertices,indices,starts,batches,a);
        sum+=weight*F*secondaryRadiance(s,w,a,z,field,scene MASK_PASS SEG_PASS);
    }
    return sum/count;
}

#endif
#ifndef RASTER_ONLY
constant bool secondary [[function_constant(1)]];
#endif
// Use the same triangle at fixed subpixel offsets for both screen gradients.
// Implicit quad derivatives changed on repeated identical poses on M5 Pro.
// The plane, tangent frame and mip levels share this footprint. Coverage
// and texture values still use the centre sample.
#ifdef LIVE_SPECIALIZE
constant bool plainLive [[function_constant(3)]];
#else
#define plainLive false
#endif
struct GradIn {
    float4 clip [[position]];
    interpolant<float3,interpolation::perspective> p;
    float3 n;
    interpolant<float2,interpolation::perspective> uv;
#ifdef LIVE
    float3 localPoint,localNormal;
#endif
};
#ifdef GLASS_INTERFACES
// Exact unpolarized power at a smooth dielectric boundary. The caller
// accounts for the radiance change along a reverse camera path.
inline float wallFresnel(float ci,float ct,float eta){
    if(eta==1)return 0;
    float s=(eta*ci-ct)/(eta*ci+ct);
    float p=(ci-eta*ct)/(ci+eta*ct);
    return .5f*(s*s+p*p);
}
#endif
#ifdef OPTICAL
constant int opticalLaw [[function_constant(2)]];
#ifdef COUNT_OPTICAL
#define OPT_ADD(slot,value) atomic_fetch_add_explicit(counters+slot,uint(value),memory_order_relaxed)
#else
#define OPT_ADD(slot,value)
#endif
inline float3 opticalDisplay(float3 L){
    float3 x=pow(1.65f*max(L,0.0f),float3(1.24f));
    return pow(x/(0.74f+x),float3(1.0f/2.2f));
}
#ifdef OPT_ATLAS
#include "budget.metal"
#endif
// Partially evaluated opaque dielectric law. b.base is tinted and b.mrc.x
// holds roughness^4. Geometric side, bias and every shadow test are unchanged.
inline float4 opticalShade(V v,float3 plane,float3 c,constant Draw &b,constant Frame &a,
 depth2d_array<float> z,array<texture3d<half>,6> field FIELD_ARG OPT_BEAM_ARG
#ifdef COUNT_OPTICAL
 ,device atomic_uint *counters
#endif
 ){
    OPT_ADD(1,1);
    float3 Vdir=normalize(a.eye.xyz-v.p),N=normalize(v.n);
    if(dot(v.n,Vdir)<0)N=-N;
    float nv=max(dot(N,Vdir),.001f),aa=b.mrc.x;
    float gv=sqrt(nv*nv*(1-aa)+aa);
    float side=dot(plane,Vdir);
// collective begin
#ifdef ARC_CLEAR
    beams.primaryClear=true;
#endif
#ifdef ARC_MODE
    beams.arcTail=noArc;
    beams.arcPrimary=!quad_is_helper_thread();
#endif
// collective end
    float3 direct=0;
    for(uint i=0;i<uint(a.lightCount);i++){
#ifdef EMITTER_COUNT
        if(a.lampOptions[i].w>0){
            direct+=sphereResponse(beamScene,beams,a.features.w>0,i,a.light[i].xyz,a.lampOptions[i].w,a.power[i].rgb,v.p,N,Vdir,plane,c,float3(.04f),aa);
            continue;
        }
#endif
        float3 d=a.light[i].xyz-v.p;
        float d2=max(dot(d,d),1e-7f);
        float3 w=d*rsqrt(d2);
        float nl=saturate(dot(N,w));
        if(nl<=0||dot(plane,w)*side<0)continue;
        #ifdef BEAM_SIDE
        float vis=beamVisibility(beamScene,beams,a,i,v.p,N,false);
#else
        float vis=visibility(z,-d,i,nl);
#endif
#if OPTICAL >= 2
        if(vis==0){OPT_ADD(5,1);continue;}
#endif
        float3 H=normalize(Vdir+w);
        float nh=saturate(dot(N,H)),vh=saturate(dot(Vdir,H));
        float den=nh*nh*(aa-1)+1;
        float D=aa/max(den*den,1e-12f);
        float G=.5f/max(nl*gv+nv*sqrt(nl*nl*(1-aa)+aa),1e-7f);
        float F=.04f+.96f*pow(1-vh,5.0f);
        direct+=a.power[i].rgb*(nl*vis*invPi/d2)*((1-F)*c+D*G*F);
    }
// collective begin
#ifdef ARC_CLEAR
    beams.primaryClear=false;
#endif
#ifdef ARC_MODE
    beams.arcPrimary=false;
#endif
// collective end
#ifdef SURFACE_BOUNCE
    float4 irradiance=primaryIncident(v.p,N,side<0?-plane:plane,a,z,beamScene,beams);
    float3 ambient=a.ambient.rgb*irradiance.a*(c+.04f),e=irradiance.rgb;
#else
    float3 w=N*N;
    float escape=a.tint.w<=0?1:w.x+w.y+w.z;
#ifdef WEIGHTED
    if(a.tint.w>0)escape=0;
#endif
    float3 ambient=a.ambient.rgb*escape*(c+.04f);
    float3 e=0;
#ifdef RECEIVER_LINKS
    if(a.tint.w>0)e=receiverField(v.p,(v.p-a.lo.xyz)/a.extent.xyz*float(GRID-1),N,a,field,scene,seg,onward);
#elif defined(WEIGHTED_LINKS)
    if(a.tint.w>0)e=linkedField((v.p-a.lo.xyz)/a.extent.xyz*float(GRID-1),N,a,field);
#else
    if(a.tint.w>0){
        OPT_ADD(2,1);
        float3 g=(v.p-a.lo.xyz)/a.extent.xyz*float(GRID-1);
#ifdef WEIGHTED
        g+=.75f*normalize(N/a.extent.xyz);
#endif
        float3 uvw=(g+.5f)/float(GRID);
#if OPTICAL == 1
        for(uint k=0;k<3;k++)e+=w[k]*float3(field[2*k+uint(N[k]<0)].sample(grid,uvw).rgb);
        OPT_ADD(3,3);
#else
        float3 terms[3]={};
#ifdef ENVELOPE
        uint j=w.x>=max(w.y,w.z)?0:(w.y>=w.z?1:2);
        float4 d=float4(field[2*j+uint(N[j]<0)].sample(grid,uvw));
        OPT_ADD(3,1);
        terms[j]=w[j]*d.rgb;
        float tail=w[(j+1)%3]+w[(j+2)%3];
        if(tail>0&&d.a<65504){
            // Include signed inputs. Monotone display maps enclose every
            // channel of the missing term. Reserve a small arithmetic margin.
            float3 center=b.emission.rgb+(terms[j]*c+ambient)+direct;
            float3 radius=abs(c)*tail*(d.a*1.002f+6.1e-5f);
            float3 low=opticalDisplay(center-radius),high=opticalDisplay(center+radius);
            if(all((high-low)*255.f+.02f<=b.mrc.y)){
                OPT_ADD(4,1);
                return float4(opticalDisplay(center),1);
            }
        }
#endif
        for(uint k=0;k<3;k++){
#ifdef ENVELOPE
            if(k==j)continue;
#endif
            if(w[k]==0)continue;
            terms[k]=w[k]*float3(field[2*k+uint(N[k]<0)].sample(grid,uvw).rgb);
            OPT_ADD(3,1);
        }
        e=terms[0]+terms[1]+terms[2];
#endif
    }
#endif
#endif
// collective begin
#if defined(ARC_MODE) && ARC_MODE!=4
    if(beams.arcTail!=noArc){
        finishArc(beams,uint2(v.clip.xy),b.emission.rgb+(e*c+ambient)+direct);
        return float4(0,0,0,1);
    }
#endif
// collective end
    return float4(opticalDisplay(b.emission.rgb+(e*c+ambient)+direct),1);
}
#endif
#ifdef CAMERA_OWNER
// Match the shade footprint for cutouts. The strict depth test keeps the
// first admitted primitive at equal depth. Zero means no coverage.
fragment uint cameraOwner(GradIn h [[stage_in]],uint id [[primitive_id]],
 constant uint &first [[buffer(13)]],constant Draw &b [[buffer(2)]],texture2d<float> t [[texture(0)]]){
    if(masked){
        float2 uv=h.uv.interpolate_at_center(),o=.5f,x=float2(.375f,0),y=x.yx;
        float2 dx=(h.uv.interpolate_at_offset(o+x)-h.uv.interpolate_at_offset(o-x))*(4.f/3.f);
        float2 dy=(h.uv.interpolate_at_offset(o+y)-h.uv.interpolate_at_offset(o-y))*(4.f/3.f);
        if(outsideDomain(uv,b.mrc.w)||t.sample(tex,uv,gradient2d(dx,dy)).a*b.base.a<b.mrc.z)discard_fragment();
    }
    return first+id;
}
// The second pass has read-only depth. Only its nearest samples can
// survive. The ID test rejects both cutout holes and true depth ties.
[[early_fragment_tests]]
#endif
fragment float4 shade(GradIn h [[stage_in]],
// collective begin
#if defined(ARC_MODE) && ARC_MODE!=4
 device float4 *arcStore [[buffer(25)]],device atomic_uint *arcCount [[buffer(26)]],
#endif
// collective end
#if SOURCE_METHOD==40 || SOURCE_METHOD==42
 constant uint &physicalBase [[buffer(29)]],
#endif
#ifdef GLASS_FAMILY
 device const GlassChart *charts [[buffer(18)]],constant uint &chartBase [[buffer(19)]],
#ifdef GLASS_ESCAPE
 device const float *cones [[buffer(22)]],
#endif
#ifdef GLASS_PACKED
 device const GlassFan *fans [[buffer(21)]],
#endif
#ifdef FAMILY_AUDIT
 device atomic_uint *glassCount [[buffer(20)]],
#endif
#endif
#ifdef CAMERA_OWNER
 uint id [[primitive_id]],constant uint &first [[buffer(13)]],texture2d<uint,access::read> owners [[texture(12)]],
#endif
#ifdef OPT_ATLAS
 texture3d<half> atlas [[texture(11)]],
#endif
#ifdef BEAM_SIDE
 device const uint *atlas [[buffer(14)]],
#ifdef BINARY_MESH
 instance_acceleration_structure binary [[buffer(16)]],
#endif
#ifdef BEAM_CHECK
 device atomic_uint *beamAudit [[buffer(15)]],
#endif
#endif
#if defined(RECEIVER_LINKS) && defined(WEIGHTED_COUNTS)
 device atomic_uint *audit [[buffer(12)]],
#endif
#ifdef COUNT_OPTICAL
 device atomic_uint *counters [[buffer(11)]],
#endif
 texture2d<float> normal [[texture(10)]],constant Frame &a [[buffer(1)]],constant Draw &b [[buffer(2)]],
 texture2d<float> t [[texture(0)]],texture2d<float> mr [[texture(1)]],texture2d<float> em [[texture(2)]],
#ifndef RASTER_ONLY
 instance_acceleration_structure scene [[buffer(4)]],
 device const Vertex *vertices [[buffer(5)]],device const uint *indices [[buffer(6)]],
 device const uint *starts [[buffer(7)]],device const HitBatch *batches [[buffer(8)]],
#endif
 depth2d_array<float> z [[texture(3)]],array<texture3d<half>,6> field [[texture(4)]]) {
#ifdef CAMERA_OWNER
    // Blended live draws follow opaque resolve with their original depth and sorting.
#ifdef LIVE
    if(!b.offset.w)
#endif
    if(owners.read(uint2(h.clip.xy)).r!=first+id){discard_fragment();return 0;}
#endif
    V v={h.clip,h.p.interpolate_at_center(),h.n,h.uv.interpolate_at_center()};
    float2 o=float2(0.5f),ox=float2(0.375f,0),oy=float2(0,0.375f);
    float3 px=h.p.interpolate_at_offset(o+ox)-h.p.interpolate_at_offset(o-ox);
    float3 py=h.p.interpolate_at_offset(o+oy)-h.p.interpolate_at_offset(o-oy);
    float2 dx=h.uv.interpolate_at_offset(o+ox)-h.uv.interpolate_at_offset(o-ox);
    float2 dy=h.uv.interpolate_at_offset(o+oy)-h.uv.interpolate_at_offset(o-oy);
    // Metal offsets are relative to the pixel corner. Scale the 3/4-pixel
    // UV secants to one pixel for mip selection. The geometric plane and
    // normalized tangent directions are invariant to a common scale of px,py.
    dx*=4.0f/3.0f;dy*=4.0f/3.0f;
    float3 plane=cross(px,py);
#ifdef BEAM_SIDE
    BeamReader beams={atlas,vertices,indices,starts,batches
#ifdef BINARY_MESH
        ,binary
#endif
#ifdef BEAM_CHECK
        ,beamAudit
#endif
    };
#if SOURCE_METHOD>=23
    beams.domainId=1+uint(h.clip.x)/16+240*(uint(h.clip.y)/16);
#if SOURCE_METHOD==40 || SOURCE_METHOD==42
    beams.domainId=physicalCell(beams,physicalBase+id-1,localWeights(beams,physicalBase+id-1,v.p-b.offset.xyz));
#endif
#endif
#endif
#ifdef RECEIVER_LINKS
    SegmentScene seg={vertices,indices,starts,batches
#ifdef WEIGHTED_COUNTS
        ,audit
#endif
    };
#endif
// collective begin
#if defined(ARC_MODE) && ARC_MODE!=4
    beams.arcStore=arcStore;beams.arcCount=arcCount;
#endif
// collective end
#ifdef OPTICAL
    OPT_ADD(0,1);
    if(opticalLaw!=0){
        float3 c=b.base.rgb;
        if(opticalLaw==2)c*=t.sample(tex,v.uv,gradient2d(dx,dy)).rgb;
#ifdef OPT_ATLAS
        return budgetShade(v,plane,c,b,a,z,atlas
#else
        return opticalShade(v,plane,c,b,a,z,field FIELD_PASS OPT_BEAM_PASS
#endif
#ifdef COUNT_OPTICAL
            ,counters
#endif
        );
    }
#endif
    float4 base=t.sample(tex,v.uv,gradient2d(dx,dy))*b.base;
    float3 orm=plainLive?float3(1):mr.sample(tex,v.uv,gradient2d(dx,dy)).rgb;
#ifdef LIVE
    float3 projected=normalize(v.n);
    if(!plainLive&&b.mappingScale.w>0){
        float3 flip=float3(1,-1,1),scale=b.mappingScale.xyz*flip;
        float3 q=h.localPoint*scale+b.mappingOffset.xyz*flip;
        float3 weights=weightsFor(h.localNormal,b.mappingScale.w);
        // Recover local position secants with the inverse placement. The
        // same footprint drives colour, packed response and tangent normals.
        float3 u=transpose(b.normals)*px*scale*(4.f/3.f);
        float3 w=transpose(b.normals)*py*scale*(4.f/3.f);
        float2 st[]={float2(-q.z,q.y),q.xz,q.xy};
        float2 du[]={float2(-u.z,u.y),u.xz,u.xy};
        float2 dv[]={float2(-w.z,w.y),w.xz,w.xy};
        float3 n=0;orm=0;base=0;
        for(int k=0;k<3;k++){
            if(weights[k]<=0)continue;
            auto grad=gradient2d(du[k],dv[k]);
            base+=weights[k]*t.sample(tex,st[k],grad);
            orm+=weights[k]*mr.sample(tex,st[k],grad).rgb;
            if(a.features.y*b.optics.w>0)
                n+=weights[k]*mapped(projected,px,py,du[k],dv[k],normal.sample(tex,st[k],grad).rgb,b.optics.z);
        }
        if(dot(n,n)>1e-20f)projected=normalize(n);
        base*=b.base;
    }
#endif
    if(masked && (outsideDomain(v.uv,b.mrc.w)||base.a<b.mrc.z))discard_fragment();
    float3 c=base.rgb*a.tint.rgb;
    float2 props=orm.bg*b.mrc.xy;
    float m=plainLive?0:saturate(props.x),r=clamp(props.y,0.065f,1.0f);
    float3 V=normalize(a.eye.xyz-v.p),N=normalize(v.n);
#ifdef LIVE
    if(a.projection.z)V=-a.forward.xyz;
    if(b.emission.w)return float4(displayRGB(air(c+b.emission.rgb,v.p,a),a),base.a);
#endif
#ifdef LIVE
    if(!plainLive&&b.mappingScale.w>0)N=projected;
    else
#endif
    if(!plainLive&&a.features.y*b.optics.w>0)N=mapped(N,px,py,dx,dy,normal.sample(tex,v.uv,gradient2d(dx,dy)).rgb,b.optics.z);
    // A normal map can cross the view tangent on a continuous opaque side.
    // Use the unperturbed side there. Keep secondary launch orientation
    // unchanged for reflective and transmissive draws.
    if(dot((b.mrc.x==0&&b.optics.x==0)?v.n:N,V)<0)N=-N;
    float nv=max(dot(N,V),0.001f);
    float tr=plainLive?0:a.features.z*b.optics.x,ior=b.optics.y;
    float dielectric=tr>0?pow((ior-1)/(ior+1),2.0f):0.04f;
    float3 diffuse=c*(1-m)*(1-tr),f0=mix(float3(dielectric),c,m);
#ifdef SURFACE_BOUNCE
    float4 e=primaryIncident(v.p,N,dot(plane,V)<0?-plane:plane,a,z,scene,beams);
#else
    float4 e=incident(v.p,N,a,field FIELD_PASS);
#endif
    float escape=e.a;
    float3 fill=e.rgb*diffuse+a.ambient.rgb*escape*(diffuse+f0);
#ifdef LIVE
    if(b.mappingOffset.w>0)fill*=orm.r;
#endif
    float3 L=(plainLive?float3(1):em.sample(tex,v.uv,gradient2d(dx,dy)).rgb)*b.emission.rgb+fill;
#ifdef RASTER_ONLY
    L+=pointResponse(v.p,N,V,diffuse,f0,r,a,z,0,plane);
#else
    #ifdef ALPHA_DIRECT
    MaskGeometry masks={vertices,indices,starts,batches};
    #endif
    if(secondary&&a.features.x>0&&m>0.001f){
        float3 R=metalReturn(v.p,v.clip.xy,N,V,c,r,a,z,field,scene,vertices,indices,starts,batches SEG_PASS);
        L+=m*(R-c*a.ambient.rgb*escape);
    }
// collective begin
#ifdef ARC_CLEAR
    beams.primaryClear=true;
#endif
#ifdef ARC_MODE
    beams.arcTail=noArc;
    beams.arcPrimary=!quad_is_helper_thread();
#endif
// collective end
    L+=pointResponse(v.p,N,V,diffuse,f0,r,a,z,scene,plane MASK_PASS PRIMARY_BEAM);
// collective begin
#ifdef ARC_CLEAR
    beams.primaryClear=false;
#endif
#ifdef ARC_MODE
    beams.arcPrimary=false;
#endif
// collective end
#if defined(LIVE) && defined(ALPHA_DIRECT) && defined(PLACED)
    // Authored wraparound diffuse fills the complement of the Lambert
    // cosine, including back-facing incidence. The lamp still needs a
    // clear path from the sheet's light-facing side. This is an artistic
    // material response, not emission or an energy-conserving BTDF.
    if(any(b.backlight.xyz>0)){
        for(uint i=0;i<uint(a.lightCount);i++){
            float3 d=a.light[i].xyz-v.p;
            bool directional=a.light[i].w!=0;
            float distance=max(length(d),.0004f);
            float3 w=directional?-a.light[i].xyz:d/distance;
            float falloff=directional?1:lampWeight(a,i,distance,-w)/(distance*distance);
            float weight=(1-saturate(dot(N,w)))*falloff;
            if(weight<=0)continue;
            if(a.lampOptions[i].x&&acceptedDistance(scene,masks,a.features.w>0,
               v.p+.0003f*w,w,.0001f,directional?1e20f:distance-.0004f,
               float3(0),float3(0),false)>0)continue;
            L+=a.power[i].rgb*(weight*invPi)*diffuse*b.backlight.xyz;
        }
    }
#endif
#ifdef GLASS_INTERFACES
    // Follow one transmitted branch through disjoint closed shells. The
    // geometric side determines the medium. Unsupported nesting, an open
    // shell or event exhaustion can lose the remaining branch.
    if(secondary&&tr>0&&m<1){
        L-=tr*(1-m)*dielectric*a.ambient.rgb*escape;
        float3 p=v.p,w=-V,n=N,wall=normalize(dot(plane,v.n)<0?-plane:plane);
        float3 tint=c,beta=1;
        float share=tr*(1-m),index=ior,medium=1;
        bool inside=false;
#ifdef GLASS_FAMILY
        uint chart=b.offset.w>1?chartBase+id:0;
        float3 shift=b.offset.xyz,emission=b.emission.rgb,paired=0;
        float finish=clamp(b.mrc.y,.065f,1.f);
        bool linked=false;
#endif
        for(int step=0;step<GLASS_INTERFACES;step++){
            if(!(index>=1&&share>0)||(dot(w,wall)>0)!=inside||(inside&&index!=medium))break;
            float3 g=inside?-wall:wall;
            if(dot(n,g)<=0)n=g;
            float nextIndex=inside?1.f:index,eta=medium/nextIndex;
            float3 bend=refract(w,n,eta),bounceDir=reflect(w,n);
            if(dot(bend,g)>0||dot(bounceDir,g)<=0){
                n=g;bend=refract(w,g,eta);bounceDir=reflect(w,g);
            }
            bool tir=dot(bend,bend)==0;
            float F=tir?1.f:wallFresnel(saturate(-dot(n,w)),saturate(-dot(n,bend)),eta);
            beta*=share;
            if(!step&&!tir){
                Landing r=land(scene,p,bounceDir,vertices,indices,starts,batches,a);
                L+=beta*F*secondaryRadiance(r,bounceDir,a,z,field,scene MASK_PASS SEG_PASS);
            }
#ifdef GLASS_FAMILY
            // Pull the outgoing term through both interfaces. The medium
            // conversion cancels exactly in the two-transmission term.
            // Keep the intermediate weight for local lighting and TIR.
            float3 before=beta;
#endif
#ifdef FAMILY_AUDIT
            if(linked&&!tir)atomic_fetch_add_explicit(glassCount+7,1u,memory_order_relaxed);
#endif
            if(tir)w=bounceDir;
            else{
#ifdef GLASS_FAMILY
                if(linked)beta=paired*(1-F);
                else
#endif
                beta*=tint*((1-F)*eta*eta);
                inside=!inside;medium=nextIndex;w=normalize(bend);
            }
            Landing h;
#ifdef GLASS_FAMILY
#ifdef GLASS_ESCAPE
            // A whole transmitted lobe terminates in the environment. Admit
            // only actual points within 2 micrometres of the convex face.
            if(!tir&&!inside&&chart&&dot(w,float3(charts[chart].p.w,charts[chart].u.w,charts[chart].v.w))>cones[chart]){
                float3 q=p-shift,bc=chartWeights(charts[chart],q);
                float3 x=0;
                for(uint k=0;k<3;k++)x+=bc[k]*float3(vertices[indices[3*(chart-1)+k]].p);
                if(all(bc>.002f)&&distance(x,q)<2e-6f){
#ifdef FAMILY_AUDIT
                    atomic_fetch_add_explicit(glassCount+8,1u,memory_order_relaxed);
                    Landing truth=land(scene,p,w,vertices,indices,starts,batches,a);
                    if(truth.hit)atomic_fetch_add_explicit(glassCount+9,1u,memory_order_relaxed);
#endif
                    L+=beta*a.ambient.rgb;
                    break;
                }
            }
#endif
#ifdef GLASS_ESCAPE_ONLY
            linked=false;
#else
            linked=!tir&&inside&&acrossGlass(charts,
#ifdef GLASS_PACKED
                fans,
#endif
                chart,shift,p,w,index,finish,tint,emission,vertices,indices,h);
#endif
            if(linked)paired=before*tint*tint*(1-F);
            else h=land(scene,p,w,vertices,indices,starts,batches,a);
            chart=h.chart;shift=h.shift;emission=h.em;finish=h.rough;
#ifdef FAMILY_AUDIT
            atomic_fetch_add_explicit(glassCount,1u,memory_order_relaxed);
            if(!tir&&inside)atomic_fetch_add_explicit(glassCount+1,1u,memory_order_relaxed);
            if(linked){
                atomic_fetch_add_explicit(glassCount+2+(step!=0),1u,memory_order_relaxed);
                Landing truth=land(scene,p,w,vertices,indices,starts,batches,a);
                if(truth.chart!=h.chart)atomic_fetch_add_explicit(glassCount+4,1u,memory_order_relaxed);
                else{
                    atomic_fetch_max_explicit(glassCount+5,as_type<uint>(length(truth.p-h.p)),memory_order_relaxed);
                    atomic_fetch_max_explicit(glassCount+6,as_type<uint>(length(truth.n-h.n)),memory_order_relaxed);
                }
            }
#endif
#else
            h=land(scene,p,w,vertices,indices,starts,batches,a);
#endif
            if(!h.hit&&inside)break;
            L+=beta*secondaryRadiance(h,w,a,z,field,scene MASK_PASS SEG_PASS);
            if(!h.hit||h.transmission<=0)break;
            p=h.p;n=h.n;wall=h.wall;tint=h.tint;index=h.ior;share=h.glassWeight;
        }
    }
#else
    // Two interfaces at most. Open sheets bend once. A back-facing
    // transmissive landing lets the path leave an approximately solid shell.
    if(secondary&&tr>0 && m<1){
        float3 wr=reflect(-V,N);
        Landing mirror=land(scene,v.p,wr,vertices,indices,starts,batches,a);
        float3 R=secondaryRadiance(mirror,wr,a,z,field,scene MASK_PASS SEG_PASS);
        float3 w=refract(-V,N,dot(v.n,V)<0?ior:1/ior);
        float F=dielectric+(1-dielectric)*pow(saturate(1-nv),5.0f);
        float3 T=0;
        if(dot(w,w)>0){
            Landing end=land(scene,v.p,w,vertices,indices,starts,batches,a);
            if(end.hit && end.back && end.transmission>0){
                float3 exitDir=refract(w,end.n,end.ior);
                if(dot(exitDir,exitDir)>0){
                    w=exitDir;
                    end=land(scene,end.p,w,vertices,indices,starts,batches,a);
                }else F=1;
            }
            T=secondaryRadiance(end,w,a,z,field,scene MASK_PASS SEG_PASS);
        }else F=1;
        L+=tr*(1-m)*(F*R+(1-F)*c*T-dielectric*a.ambient.rgb*escape);
    }
#endif
#endif
#ifdef LIVE
    return float4(displayRGB(air(L,v.p,a),a),b.offset.w?base.a:1);
#endif
// collective begin
#if defined(ARC_MODE) && ARC_MODE!=4
    if(beams.arcTail!=noArc){
        finishArc(beams,uint2(h.clip.xy),L);
        return float4(0,0,0,1); // overwritten after all linear contributions arrive
    }
#endif
// collective end
    float3 x=pow(1.65f*max(L,0.0f),float3(1.24f));
    return float4(pow(x/(0.74f+x),float3(1.0f/2.2f)),1);
}

#ifdef TURNS
#include "turned_shade.metal"
#endif
