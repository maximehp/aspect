// Project the padded box and replace its depth by actual first surface depth.
// Evaluate only the exit face, which remains present if near clipping removes entry.
// appendTurns emits each box in paired z-,z+,y-,y+,x-,x+ triangle groups.
inline bool entering(uint primitive,float3 d){
    uint face=primitive/2;
    float slope=d[2-face/2];
    return (face&1)?slope<=0:slope>=0;
}
struct TurnDepth {float z [[depth(any)]];};
fragment TurnDepth turnShadow(LayerVertex h [[stage_in]],uint primitive [[primitive_id]],constant Frame &a [[buffer(1)]],
 constant Draw &b [[buffer(2)]],device const Vertex *vertices [[buffer(5)]]){
    float3 origin=a.light[h.layer/6].xyz;
    float2 q=h.clip.xy*float2(2,-2)/float(a.shadowSize)+float2(-1,1);
    float3 d=worldDir(q,h.layer%6);
    if(entering(primitive,d))discard_fragment();
    TurnHit hit=turnHit(turnData(vertices,b.mrc.w),origin-b.offset.xyz,d,NEAR_Z,1e20f);
    if(hit.t<=0)discard_fragment();
    return {NEAR_Z/hit.t};
}
struct TurnPixel {float4 rgb [[color(0)]];float z [[depth(any)]];};
fragment TurnPixel turnEye(V h [[stage_in]],uint primitive [[primitive_id]],constant Frame &a [[buffer(1)]],constant Draw &b [[buffer(2)]],
#ifdef BEAM_SIDE
 device const uint *atlas [[buffer(14)]],
#endif
 instance_acceleration_structure scene [[buffer(4)]],device const Vertex *vertices [[buffer(5)]],
 device const uint *indices [[buffer(6)]],device const uint *starts [[buffer(7)]],
 device const HitBatch *batches [[buffer(8)]],texture2d<float> t [[texture(0)]],
 depth2d_array<float> z [[texture(3)]],array<texture3d<half>,6> field [[texture(4)]]){
    float2 q=h.clip.xy*float2(1.f/1920,-1.f/1080)+float2(-1,1);
    float3 d=a.forward.xyz+q.x*a.right.xyz+q.y*a.up.xyz;
    device const float4 *data=turnData(vertices,b.mrc.w);
    if(entering(primitive,d))discard_fragment();
    TurnHit hit=turnHit(data,a.eye.xyz-b.offset.xyz,d,NEAR_Z,1e20f);
    if(hit.t<=0)discard_fragment();
    float3 p=fma(d,hit.t,a.eye.xyz),Vdir=-normalize(d),N=hit.n;
    if(dot(N,Vdir)<0)N=-N;
    // Differentiate the perspective ray on the local tangent plane.
    float dn=min(dot(d,N),-1e-7f);
    float3 dx=a.right.xyz/1920,dy=-a.up.xyz/1080;
    dx=(dx-d*(dot(dx,N)/dn))*hit.t;
    dy=(dy-d*(dot(dy,N)/dn))*hit.t;
    float2 gx=float2(dot(dx,data[1].xyz),dot(dx,data[2].xyz))*data[1].w;
    float2 gy=float2(dot(dy,data[1].xyz),dot(dy,data[2].xyz))*data[1].w;
    float3 c=t.sample(tex,hit.uv,gradient2d(gx,gy)).rgb*b.base.rgb*a.tint.rgb;
    float m=saturate(b.mrc.x),r=clamp(b.mrc.y,.065f,1.f);
    float3 diffuse=c*(1-m),f0=mix(float3(.04f),c,m);
    float4 e=incident(p,N,a,field);
#ifdef BEAM_SIDE
    BeamReader beams={atlas,vertices,indices,starts,batches};
#endif
    float3 L=b.emission.rgb+e.rgb*diffuse+a.ambient.rgb*e.a*(diffuse+f0);
    if(a.features.x>0&&m>.001f){
        float3 R=metalReturn(p,h.clip.xy,N,Vdir,c,r,a,z,field,scene,vertices,indices,starts,batches SEG_PASS);
        L+=m*(R-c*a.ambient.rgb*e.a);
    }
    L+=pointResponse(p,N,Vdir,diffuse,f0,r,a,z,scene,N PRIMARY_BEAM);
    float3 x=pow(1.65f*max(L,0.0f),float3(1.24f));
    return {float4(pow(x/(.74f+x),float3(1.f/2.2f)),1),NEAR_Z/hit.t};
}
