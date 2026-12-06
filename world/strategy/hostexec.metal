// Executed only on the validated opaque, direct-only packet. The selected
// outgoing direction has two possible origins under the host's self test.
// Enclose both before fetching vertices. Preserve the previous exact fallback.
inline uint hx_options(){return uint(kernel_data_fetch(lights,0).max_bounces)-512u;}
inline bool hx_line(float3 p,float3 n,float3 w,bool radial,float cosine){
    float3 alt=ray_offset(p,n);
    float delta=length(alt-p);
    for(int i=0;i<2;i++){
        const device KernelLight *l=&kernel_data_fetch(lights,i);
        float3 v=l->co-p;
        float d=length(v);
        float r=l->spot.radius+delta;
        float pad=.0001f*(1.f+reduce_max(fabs(p))+d);
        if(radial){
            if(!(fabs(dot(w,v)-d*cosine)>(r+pad)*(1.f+cosine)+.002f*d))return false;
        }else{
            float3 q=v-dot(v,w)*w;
            if(!(dot(q,q)>(r+pad)*(r+pad)))return false;
        }
    }
    return true;
}
// Pull the support test into the sampling map. The fallback recomputes
// the exact original sample and its density only if there can be light.
inline int hx_pre(thread const ShaderData *sd,thread const ShaderClosure *sc,float3 u,uint opts){
    float3 w;
    if(sc->type==CLOSURE_BSDF_DIFFUSE_ID){
        if(opts&8u){
            float2 a=2.f*make_float2(u)-1.f;
            float c=safe_sqrtf(1.f-max(a.x*a.x,a.y*a.y));
            if(hx_line(sd->P,sd->Ng,sc->N,true,c))return 1;
        }
        float pdf;
        sample_cos_hemisphere(sc->N,make_float2(u),&w,&pdf);
    }else if(sc->type==CLOSURE_BSDF_MICROFACET_GGX_ID){
        const thread MicrofacetBsdf *b=(const thread MicrofacetBsdf *)sc;
        float3 N=b->N,I=sd->wi,H=N;
        if(b->alpha_x!=b->alpha_y||!(dot(N,I)>0.f))return 0;
        if(bsdf_microfacet_eval_flag(b)){
            float3 X,Y;make_orthonormals(N,&X,&Y);
            float3 J=make_float3(dot(X,I),dot(Y,I),dot(N,I));
            float3 h=microfacet_ggx_sample_vndf(J,b->alpha_x,b->alpha_y,make_float2(u));
            H=to_global(h,X,Y,N);
        }
        w=2.f*dot(H,I)*H-I;
    }else return 0;
    return hx_line(sd->P,sd->Ng,normalize(w),false,0.f)?2:0;
}
inline bool hx_accept(bool proposed,uint flags) {
    return (flags&4u)?simd_all(proposed):proposed;
}
