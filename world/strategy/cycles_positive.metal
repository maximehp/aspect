// Private Blender 4.5.2 overlay, pinned direct-only opaque packet.
// Cache observations can be arbitrarily stale within a batch. They change
// variance, never supply visibility or certify a zero correction.
inline uint positive_hash(uint x) {
    x^=x>>16; x*=0x7feb352du; x^=x>>15; x*=0x846ca68bu;
    return x^(x>>16);
}
inline uint positive_bucket(uint pixel,int lamp,uint cap) {
    // Consecutive four-pixel strips and nearby rows share outcomes.
    uint cell=(pixel%3840u)/4u+960u*((pixel/3840u)/4u);
    return (cell*2u+uint(lamp))%cap;
}
inline float3 positive_one(KernelGlobals kg,thread const ShaderData *sd,int mode,int lamp,uint pixel,uint cap,
                           float3 diffuse,thread bool &stable) {
    const device KernelLight *l=&kernel_data_fetch(lights,lamp);
    if(l->type!=LIGHT_POINT || !l->spot.is_sphere){stable=false;return float3(0);}
    float3 E;
    if(!surface_shader_constant_emission(kg,l->shader_id,&E)){stable=false;return float3(0);}
    float3 d=l->co-sd->P;
    float d2=dot(d,d),r=l->spot.radius;
    if(!(d2>r*r&&r>0)){stable=false;return float3(0);}
    uint index=positive_bucket(pixel,lamp,cap);
    device atomic_uint *slot=(device atomic_uint *)&INTEGRATOR_STATE_ARRAY_WRITE(index,shadow_isect,0,object);
    uint h=(mode!=5&&mode!=6&&mode!=20)?atomic_load_explicit(slot,memory_order_relaxed):3u;
    // Four recent visibility bits and a leading sentinel. Missing or
    // mixed support is cheap to represent. Every state retains both signs.
    uint seen=h==0?0:min(4u,31u-clz(h));
    uint mask=(1u<<seen)-1u;
    uint bright=popcount(h&mask);
    float v=seen?float(bright)/float(seen):0.75f;
    float s2=r*r/d2,cosine=dot(sd->N,d)*rsqrt(d2);
    stable=seen>=3u && (bright==0u || (bright==seen&&cosine>sqrt(s2)&&s2<0.06f));
    float3 strength=make_float3(l->strength[0],l->strength[1],l->strength[2]);
    return aspect_cap_cosine(s2,max(0.f,cosine),diffuse*E*strength*(v*l->spot.eval_fac));
}

inline uint positive_key(IntegratorState state,uint salt) {
    uint pixel=INTEGRATOR_STATE(state,path,render_pixel_index);
    uint sample=INTEGRATOR_STATE(state,path,sample);
    return positive_hash(pixel^positive_hash(sample+salt)^positive_hash(uint(kernel_data.integrator.seed)));
}
inline void positive_deliver(KernelGlobals kg,IntegratorState state,device float *render_buffer,float3 v) {
    device float *buf=film_pass_pixel_render_buffer(kg,state,render_buffer);
    film_write_combined_pass(kg,INTEGRATOR_STATE(state,path,flag),INTEGRATOR_STATE(state,path,sample),v,buf);
}
inline float3 positive_albedo(thread const ShaderData *sd) {
    float3 d=0;
    for(int i=0;i<sd->num_closure;i++){
        const thread ShaderClosure *sc=&sd->closure[i];
        if(CLOSURE_IS_BSDF_DIFFUSE(sc->type))d+=sc->weight;
    }
    return d;
}
inline void positive_count(KernelGlobals kg,IntegratorState state,device float *film,float3 v) {
    device float *buf=film_pass_pixel_render_buffer(kg,state,film);
    film_write_pass_spectrum(buf+kernel_data.film.pass_combined,v);
}
inline bool positive_split(KernelGlobals kg,IntegratorState state,thread const ShaderData *sd,
                            int mode,int lamp,float selection,device float *render_buffer,thread float &gain) {
    uint cap=uint(INTEGRATOR_STATE_ARRAY(0,shadow_isect,0,prim));
    if(!cap)return false;
    uint pixel=INTEGRATOR_STATE(state,path,render_pixel_index);
    bool stable=false;
    float3 B=0;
    if(mode!=1){
        float3 diffuse=positive_albedo(sd);
        if(lamp>=0){
            B=positive_one(kg,sd,mode,lamp,pixel,cap,diffuse,stable)/selection;
        }else{
            bool stable2=false;
            B=positive_one(kg,sd,mode,0,pixel,cap,diffuse,stable);
            B+=positive_one(kg,sd,mode,1,pixel,cap,diffuse,stable2);
            stable=stable&&stable2;
        }
        B*=INTEGRATOR_STATE(state,path,throughput);
        if(!all(isfinite(B)))return false;
    }
    if(mode==4&&!stable)return false;
    uint key=positive_key(state,0xd1b54a35u);
    gain=((key&1u)^uint(mode==6))?2.f:0.f;
    if(mode==17||mode==19)positive_count(kg,state,render_buffer,float3(1,any(B>0.f),gain==0));
    if(mode!=1)positive_deliver(kg,state,render_buffer,aspect_residual_base(B,gain));
    return gain==0;
}

// Fuse both PDF walks for a two-light subtree. The empty distant sibling
// still requires the parent admission test. A pair of singleton leaves
// uses the same extrema as one two-record leaf, including the zero-min case.
inline bool positive_pair(KernelGlobals kg,thread const ShaderData *sd,int receiver,
                          int a,int b,thread float &q,thread float &t) {
    const device KernelLightTreeNode *node=&kernel_data_fetch(light_tree_nodes,light_tree_root_node_index(kg,receiver));
    bool trans=(sd->flag&SD_BSDF_HAS_TRANSMISSION)!=0;
    if(!is_leaf(node)&&node->type==LIGHT_TREE_INNER){
        int l=node->inner.left_child,r=node->inner.right_child;
        const device KernelLightTreeNode *right=&kernel_data_fetch(light_tree_nodes,r);
        if(is_leaf(right)&&right->num_emitters==0){
            float p;
            if(!get_left_probability<false>(kg,sd->P,sd->N,0.f,trans,l,r,p)||p!=1.f)return false;
            node=&kernel_data_fetch(light_tree_nodes,l);
        }
    }
    int lo,hi;
    if(is_leaf(node)&&node->num_emitters==2){
        lo=node->leaf.first_emitter;hi=lo+1;
    }else if(node->type==LIGHT_TREE_INNER){
        const device KernelLightTreeNode *l=&kernel_data_fetch(light_tree_nodes,node->inner.left_child);
        const device KernelLightTreeNode *r=&kernel_data_fetch(light_tree_nodes,node->inner.right_child);
        if(!is_leaf(l)||!is_leaf(r)||l->num_emitters!=1||r->num_emitters!=1)return false;
        lo=l->leaf.first_emitter;hi=r->leaf.first_emitter;
    }else return false;
    if(!((lo==a&&hi==b)||(lo==b&&hi==a)))return false;
    float x,y,z,w;
    light_tree_emitter_importance<false>(kg,sd->P,sd->N,0.f,trans,a,x,y);
    light_tree_emitter_importance<false>(kg,sd->P,sd->N,0.f,trans,b,z,w);
    if(!(x+z>0.f))return false;
    float v=x==0.f?0.f:z==0.f?1.f:.5f;
    q=.5f*(x/(x+z)+(y+w>0.f?y/(y+w):v));
    t=.5f*(z/(x+z)+(y+w>0.f?w/(y+w):1.f-v));
    return true;
}

// Two active finite lamps. The adapter rejects other emitters and links.
// Use both true selection probabilities. Retain each one in the original
// MIS formula and pay the change of distribution on the complete answer.
inline int positive_choose(KernelGlobals kg,IntegratorState state,thread const ShaderData *sd,
                           int mode,int receiver,float u,device float *film,thread LightSample *ls,
                           thread float &gain) {
    uint cap=uint(INTEGRATOR_STATE_ARRAY(0,shadow_isect,0,prim));
    if(!cap)return -1;
    uint pixel=INTEGRATOR_STATE(state,path,render_pixel_index);
    uint flags=(sd->flag&SD_BSDF_HAS_TRANSMISSION)?PATH_RAY_MIS_HAD_TRANSMISSION:0;
    int a=kernel_data_fetch(light_to_tree,0),b=kernel_data_fetch(light_to_tree,1);
    if(a<0||b<0||kernel_data_fetch(light_tree_emitters,a).light.id!=-1||
       kernel_data_fetch(light_tree_emitters,b).light.id!=-2)return -1;
    float q=0,t=0;
    bool pair=mode>=14&&positive_pair(kg,sd,receiver,a,b,q,t);
    if(!pair||mode==16){
        float u0=light_tree_pdf<false>(kg,sd->P,sd->N,0.f,flags,0,a,receiver);
        float u1=light_tree_pdf<false>(kg,sd->P,sd->N,0.f,flags,0,b,receiver);
        if(mode==16)positive_count(kg,state,film,float3(1,pair,pair&&(fabs(u0-q)>1.e-6f||fabs(u1-t)>1.e-6f)));
        q=u0;t=u1;
    }
    if(!(q>=0.f&&t>=0.f&&fabs(q+t-1.f)<.00002f))return -1;
    float3 d=positive_albedo(sd)*INTEGRATOR_STATE(state,path,throughput);
    bool sa=false,sb=false;
    float3 A=positive_one(kg,sd,mode,0,pixel,cap,d,sa);
    float3 B=positive_one(kg,sd,mode,1,pixel,cap,d,sb);
    if(!(all(isfinite(A))&&all(isfinite(B))))return -1;
    // A weak or badly supported model should not carry a large negative tail.
    if(q<.04f)A=0;
    if(t<.04f)B=0;
    if(mode==18)positive_count(kg,state,film,float3(1,any(A+B>0.f),q>0&&t>0));
    if(mode==21){A*=.5f;B*=.5f;}
    float proposal=q/(q+t);
    if((mode==10||mode==15)&&q>0.f&&t>0.f){
        float ha=length(A),hb=length(B);
        if(ha+hb>0.f)proposal=.5f*proposal+.5f*ha/(ha+hb);
    }
    if(q>0.f&&t>0.f&&!(proposal>1.e-5f&&proposal<.99999f))return -1;
    gain=1;
    if(mode==9){
        if(!(positive_key(state,0xd1b54a35u)&1u)){
            positive_deliver(kg,state,film,A+B);
            return 0;
        }
        gain=2;
    }
    // Quantize explicitly to the 24-bit generator grid and pay that mass.
    proposal=floor(proposal*16777216.f)*(1.f/16777216.f);
    bool first=u<proposal;
    ls->emitter_id=first?a:b;
    ls->pdf_selection=first?q:t;
    float inv=gain/(first?proposal:1.f-proposal);
    if(mode!=7&&mode!=15)positive_deliver(kg,state,film,A+B-(first?A:B)*inv);
    gain=ls->pdf_selection*inv;
    return 1;
}
