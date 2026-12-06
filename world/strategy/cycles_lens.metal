// Pinned opaque direct packet. Learn a proposed silhouette from prior
// MetalRT traversal. The predictor changes variance, never proves a miss.
inline uint lens_index(uint pixel,int lamp,uint cap){
    uint cell=(pixel%3840u)/4u+960u*((pixel/3840u)/4u);
    return (cell*2u+uint(lamp))%cap;
}
// Additional optional two-observation model. Capacity lives in prim[0].
// The other prim words store two 16-bit angular locations with validity.
// A collision can only select a poor predictor. No contact is inferred.
inline void lens_learn(uint pixel,int lamp,float3 origin,float3 direction,bool dark){
    uint cap=uint(INTEGRATOR_STATE_ARRAY(0,shadow_isect,0,prim));
    if(cap<2)return;
    const device KernelLight *l=&kernel_data_fetch(lights,lamp);
    float3 d=l->co-origin;float len=length(d),r=l->spot.radius;
    if(!(len>r&&r>0))return;
    float3 x,y;make_orthonormals(d/len,&x,&y);
    float2 uv=float2(dot(direction,x),dot(direction,y))*(len/r);
    uint2 uv8=uint2(clamp(uv,-1.f,1.f)*63.f+63.5f);
    uint value=0x8000u|uv8.x|(uv8.y<<7);
    uint index=1u+lens_index(pixel,lamp,cap-1u);
    device atomic_uint *slot=(device atomic_uint *)&INTEGRATOR_STATE_ARRAY_WRITE(index,shadow_isect,0,prim);
    uint old=atomic_load_explicit(slot,memory_order_relaxed);
    uint next=dark?((old&0xffff0000u)|value):((old&0xffffu)|(value<<16));
    atomic_store_explicit(slot,next,memory_order_relaxed);
}
inline float3 lens_decode(uint word,float s){
    float2 uv=(float2(float(word&127u),float((word>>7)&127u))-63.f)/63.f;
    uv*=s/max(1.f,length(uv));
    return float3(uv,sqrt(max(0.f,1.f-dot(uv,uv))));
}
inline bool lens_bisector(uint pixel,int lamp,uint cap,float3 z,float s,thread float3 &n){
    if(cap<2)return false;
    uint index=1u+lens_index(pixel,lamp,cap-1u);
    device atomic_uint *slot=(device atomic_uint *)&INTEGRATOR_STATE_ARRAY_WRITE(index,shadow_isect,0,prim);
    uint h=atomic_load_explicit(slot,memory_order_relaxed);
    if((h&0x80008000u)!=0x80008000u)return false;
    float3 v=lens_decode(h>>16,s)-lens_decode(h,s);
    if(!(dot(v,v)>1.e-6f*s*s))return false;
    float3 x,y;make_orthonormals(z,&x,&y);
    n=normalize(x*v.x+y*v.y+z*v.z);
    return true;
}
// Separate counter domains for angular randomization and residual coins.
inline uint lens_mix(uint x) {
    x^=x>>16; x*=0x7feb352du; x^=x>>15; x*=0x846ca68bu;
    return x^(x>>16);
}
inline float lens_draw(uint key,uint salt){
    return float(lens_mix(key^salt)>>8)*(1.f/16777216.f);
}
struct LensLaw {
    float3 n,axis,response;
    float t;
};
inline int lens_geometry(thread const ShaderData *sd,int lamp,uint pixel,uint cap,
                         float3 d,float r,float s,float3 z,thread float3 &normal) {
    uint index=lens_index(pixel,lamp,cap);
    device atomic_uint *slot=(device atomic_uint *)&INTEGRATOR_STATE_ARRAY_WRITE(index,shadow_isect,0,object);
    uint hint=atomic_load_explicit(slot,memory_order_relaxed);
    if(hint==0xffffffffu)return 0;
    int object=int(hint>>22),prim=int(hint&0x3fffffu);
    if(sd->object==object&&sd->prim==prim)return 1;
    uint flags=kernel_data_fetch(object_flag,object);
    if((flags&SD_OBJECT_MOTION)||kernel_data_fetch(objects,object).primitive_type!=PRIMITIVE_TRIANGLE)return 1;
    uint3 ids=kernel_data_fetch(tri_vindex,prim);
    float3 a=kernel_data_fetch(tri_verts,ids.x);
    float3 b=kernel_data_fetch(tri_verts,ids.y);
    float3 c=kernel_data_fetch(tri_verts,ids.z);
    if(!(flags&SD_OBJECT_TRANSFORM_APPLIED)){
        Transform tr=kernel_data_fetch(objects,object).tfm;
        a=transform_point(&tr,a);b=transform_point(&tr,b);c=transform_point(&tr,c);
    }
    a-=sd->P;b-=sd->P;c-=sd->P;
    float3 plane=cross(b-a,c-a);
    float h=dot(plane,a),w=h<0.f?-1.f:1.f;
    if(!(fabs(h)>.00001f*length(plane)&&w*dot(plane,d-a)>r*length(plane)))return 3;
    float3 edges[3]={w*cross(a,b),w*cross(b,c),w*cross(c,a)};
    float smallest=s;int active=0;
    #pragma unroll
    for(int j=0;j<3;j++){
        float len2=dot(edges[j],edges[j]);
        if(!(len2>1.e-18f))return 4;
        float3 u=edges[j]*rsqrt(len2);
        float g=dot(z,u);
        if(!(g>-s))return 4;
        if(g<s)active++;
        if(g<smallest){normal=-u;smallest=g;}
    }
    // All non-crossing planes positive => full predicted blockage.
    // One crossing gives the exact ideal silhouette. Several crossings
    // use the most restrictive edge as an explicitly approximate law.
    if(!active)return 5;
    return active==1?7:8;
}
inline int lens_build(KernelGlobals kg,IntegratorState state,thread ShaderData *sd,
                      int lamp,float selection,int mode,thread LensLaw &law){
    uint cap=uint(INTEGRATOR_STATE_ARRAY(0,shadow_isect,0,prim));
    if(!cap||uint(lamp)>=2u||!(selection>0.f))return 0;
    uint pixel=INTEGRATOR_STATE(state,path,render_pixel_index);
    const device KernelLight *l=&kernel_data_fetch(lights,lamp);
    float3 d=l->co-sd->P;
    float dd=dot(d,d),r=l->spot.radius;
    if(l->type!=LIGHT_POINT||!l->spot.is_sphere||!(dd>r*r&&r>0.f))return 1;
    float t=r*r/dd,s=sqrt(t);
    float3 z=d*rsqrt(dd);
    float cos0=dot(sd->N,z);
    if(!(t>1.e-8f&&t<.99999f&&cos0>s+1.e-5f))return 2;
    int status=(mode==315||mode==318)?0:lens_geometry(sd,lamp,pixel,cap,d,r,s,z,law.n);
    if(mode>=315&&status!=7&&lens_bisector(pixel,lamp,cap,z,s,law.n))status=9;
    if(status<7)return status;
    float3 E;
    if(!surface_shader_constant_emission(kg,l->shader_id,&E))return 6;
    float3 albedo=0;
    for(int i=0;i<sd->num_closure;i++){
        const thread ShaderClosure *sc=&sd->closure[i];
        if(CLOSURE_IS_BSDF_DIFFUSE(sc->type))albedo+=sc->weight;
    }
    if(mode==314){
        BsdfEval b0;
        float pdf=surface_shader_bsdf_eval(kg,state,sd,z,&b0,l->shader_id);
        float p=selection/(M_PI_F*aspect_cap(t).area);
        albedo=bsdf_eval_sum(&b0)*(M_PI_F*light_sample_mis_weight_nee(kg,p,pdf)/cos0);
    }
    float3 strength=make_float3(l->strength[0],l->strength[1],l->strength[2]);
    law.response=INTEGRATOR_STATE(state,path,throughput)*albedo*E*strength*(l->spot.eval_fac/selection);
    law.t=t;law.axis=z;
    if(!(all(isfinite(law.response))&&any(law.response>0.f)))return 6;
    return status;
}
inline void lens_count(KernelGlobals kg,IntegratorState state,device float *film,float3 v){
    device float *buf=film_pass_pixel_render_buffer(kg,state,film);
    film_write_pass_spectrum(buf+kernel_data.film.pass_combined,v);
}
inline void lens_add(KernelGlobals kg,IntegratorState state,device float *film,float3 v){
    device float *buf=film_pass_pixel_render_buffer(kg,state,film);
    film_write_combined_pass(kg,INTEGRATOR_STATE(state,path,flag),INTEGRATOR_STATE(state,path,sample),v,buf);
}
inline bool lens_sample(KernelGlobals kg,IntegratorState state,thread ShaderData *sd,
                        float3 random,int receiver,uint bounce,uint flags,thread LightSample *ls,
                        device float *film,thread float &gain){
    if(!light_tree_sample<false>(kg,random.z,sd->P,sd->N,0.f,receiver,sd->flag,ls))return false;
    int lamp=~kernel_data_fetch(light_tree_emitters,ls->emitter_id).light.id;
    int mode=int(kernel_data_fetch(lights,0).max_bounces);
    uint pixel=INTEGRATOR_STATE(state,path,render_pixel_index);
    uint sample=INTEGRATOR_STATE(state,path,sample);
    uint key=lens_mix(pixel)^lens_mix(sample+0xd1b54a35u)^lens_mix(uint(kernel_data.integrator.seed));
    if(mode!=307&&mode!=308){
        random.x=lens_draw(key,0x764c86bdu);random.y=lens_draw(key,0xd63072c1u);
    }
    LensLaw b={};
    int status=(mode==301||mode==308)?0:lens_build(kg,state,sd,lamp,ls->pdf_selection,mode,b);
    if(mode==318)lens_count(kg,state,film,float3(1,status==9,status==9&&dot(b.n,b.axis)<0.f));
    if(mode==310)lens_count(kg,state,film,float3(status>0,status==7,status==8));
    bool active=status>=7&&(mode!=313||status==7);
    if(!active)return light_sample<false>(kg,random,sd->time,sd->P,sd->N,receiver,sd->flag,bounce,flags,ls);
    if(mode==316&&status!=7)b.response*=.5f;
    if(mode==317){
        return light_sample<false>(kg,random,sd->time,sd->P,sd->N,receiver,sd->flag,bounce,flags,ls);
    }
    if(mode==309)b.n=b.axis; // Same admission, whole-cap moment only.
    float3 moment=mode==306?aspect_poly_lens(b.t,b.axis,b.n):aspect_lens(b.t,b.axis,b.n);
    float3 integral=b.response*dot(sd->N,moment);
    if(mode==312||mode==305)integral=0;
    if(mode==303||mode==312){
        if(lens_draw(key,0x4abc5d81u)<.5f){
            lens_add(kg,state,film,integral);
            return false;
        }
        gain=2;
    }
    // Accepted point lamps have no further stochastic rejection here.
    // Inactive feature sets never enter this path. Preserve a failed
    // conditional draw as zero if the upstream API changes.
    if(!light_sample<false>(kg,random,sd->time,sd->P,sd->N,receiver,sd->flag,bounce,flags,ls)){
        lens_add(kg,state,film,integral);
        return false;
    }
    bool bright=dot(b.n,ls->D)>0.f;
    if(mode==304||mode==305){
        float blocked=1.f-aspect_lens_fraction(b.t,dot(b.axis,b.n));
        // Replace half the predicted dark draws once. Restore the exact
        // nominal angular and tree density for host MIS on either draw.
        if(!bright&&lens_draw(key,0xa3f0d177u)<.5f){
            random.x=lens_draw(key,0x249c1773u);random.y=lens_draw(key,0x9f01d471u);
            if(!light_sample<false>(kg,random,sd->time,sd->P,sd->N,receiver,sd->flag,bounce,flags,ls))return false;
            bright=dot(b.n,ls->D)>0.f;
        }
        gain=1.f/(1.f+.5f*(blocked-float(!bright)));
    }
    float3 model=0;
    if(bright&&mode!=312&&mode!=305)
        model=b.response*(aspect_cap(b.t).area*dot(sd->N,ls->D));
    float3 signedTerm=integral-gain*model;
    if(mode==311)lens_count(kg,state,film,float3(any(signedTerm>0.f),any(signedTerm<0.f),bright));
    lens_add(kg,state,film,signedTerm);
    return true;
}
