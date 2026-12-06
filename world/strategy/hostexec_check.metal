// Compare optically consumed fields only. Skip padding, unreferenced
// closure storage and private pointers. Scope is the admitted packet.
struct HxOptical {
    int type;
    float4 weight,N;
    float4 rough;
    float3 f0;
};
inline HxOptical hx_read(thread const ShaderClosure *s){
    HxOptical q={};
    q.type=int(s->type);
    q.weight=float4(s->weight,s->sample_weight);
    q.N=float4(s->N,0.f);
    if(s->type==CLOSURE_BSDF_MICROFACET_GGX_ID){
        thread const MicrofacetBsdf *b=(thread const MicrofacetBsdf *)s;
        q.rough=float4(b->alpha_x,b->alpha_y,b->energy_scale,b->ior);
        q.N.w=float(b->fresnel_type);
        if(b->fresnel_type==MicrofacetFresnel::GENERALIZED_SCHLICK)
            q.f0=((thread const FresnelGeneralizedSchlick*)b->fresnel)->f0;
        else if(b->fresnel_type==MicrofacetFresnel::F82_TINT)
            q.f0=((thread const FresnelF82Tint*)b->fresnel)->f0;
        else q.type=-1;
    }else if(s->type!=CLOSURE_BSDF_DIFFUSE_ID)q.type=-1;
    return q;
}
inline bool hx_near(HxOptical a,HxOptical b,float e){
    return a.type>=0&&a.type==b.type&&all(abs(a.N-b.N)<=e)&&
           all(abs(a.weight-b.weight)<=e)&&all(abs(a.rough-b.rough)<=e)&&
           all(abs(a.f0-b.f0)<=e);
}
