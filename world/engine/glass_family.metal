// A connector defines a smooth map of (entrance position, transmitted
// direction) to exit position and normal. Restrict its domain to the
// relative interiors at both ends. The compiler checked the whole convex
// join against other geometry over the permitted translation envelope.
struct GlassChart {float4 p,u,v; uint4 next;};
inline float3 chartWeights(device const GlassChart &c,float3 p){
    float3 d=p-c.p.xyz;
    float u=dot(d,c.u.xyz),v=dot(d,c.v.xyz);
    return float3(1-u-v,u,v);
}
#ifdef GLASS_PACKED
// Four independent plane and interior tests in a lane-friendly layout.
// Coefficients use the entrance corner as the origin to limit cancellation.
struct GlassFan {float4 n[4],u[4],v[4];};
inline float4 fanDot(device const float4 *f,float3 v){
    return f[0]*v.x+f[1]*v.y+f[2]*v.z;
}
#endif
inline bool acrossGlass(device const GlassChart *table,
#ifdef GLASS_PACKED
    device const GlassFan *fans,
#endif
    uint first,float3 offset,
    float3 p,float3 w,float index,float rough,float3 tint,float3 emission,
    device const Vertex *vertices,device const uint *indices,thread Landing &s){
    if(!first)return false;
    device const GlassChart &a=table[first];
    uint4 ids=a.next;
    if(!ids.x)return false;
    float3 localP=p-offset;
    float3 src=float3(a.p.w,a.u.w,a.v.w);
    if(any(chartWeights(a,localP)<.002f)||abs(dot(src,localP-a.p.xyz))>1e-6f||dot(w,src)>-.05f)return false;
#ifdef GLASS_PACKED
    device const GlassFan &f=fans[first];
    float3 q=localP-a.p.xyz;
    float4 d=fanDot(f.n,w),depth=(f.n[3]-fanDot(f.n,q))/max(d,.05f);
    float4 u=f.u[3]+fanDot(f.u,q)+depth*fanDot(f.u,w);
    float4 v=f.v[3]+fanDot(f.v,q)+depth*fanDot(f.v,w);
    bool4 ok=(ids!=0)&(d>=.05f)&(depth>=.00021f)&(u>=.002f)&(v>=.002f)&((u+v)<=.998f);
    if(!any(ok))return false;
    {
        uint i=ok.x?0:ok.y?1:ok.z?2:3;
        uint id=ids[i];float t=depth[i];
        float3 bc=float3(1-u[i]-v[i],u[i],v[i]);
        device const GlassChart &b=table[id];
        float3 normal=float3(b.p.w,b.u.w,b.v.w);
#else
    for(uint i=0;i<GLASS_FAMILY;i++){
        uint id=ids[i];
        if(!id)break;
        device const GlassChart &b=table[id];
        float3 normal=float3(b.p.w,b.u.w,b.v.w);
        float cosOut=dot(normal,w);
        if(cosOut<.05f)continue;
        float t=dot(b.p.xyz-localP,normal)/cosOut;
        if(t<.00021f)continue;
        float3 bc=chartWeights(b,localP+t*w);
        if(any(bc<.002f))continue;
#endif
        uint j=3*(id-1);
        float3 n=0;
        for(uint k=0;k<3;k++)n+=bc[k]*float3(vertices[indices[j+k]].n);
        n=normalize(n);
        s=Landing{};s.chart=id;s.shift=offset;
        s.hit=true;s.p=p+t*w;s.n=dot(n,w)>0?-n:n;s.wall=normal;
        s.tint=tint;s.ior=index;s.glassWeight=s.transmission=1;
        s.em=emission;s.rough=rough;s.f0=.04f;
        return true;
    }
    return false;
}
