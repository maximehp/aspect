// Supplied shifted predicate, actual current launch and finite endpoint.
// Atomic object/primitive pair only proposes a blocker. The host resets
// the prefix and excludes this private slot from every opaque compaction.
inline uint hx_index(uint pixel,float3 D,int lamp,uint cap,uint opts){
    if(opts&256u){
        uint tile=pixel%3840u/4u+960u*(pixel/3840u/4u);
        return (tile*2u+uint(lamp))%cap;
    }
    uint octant=uint(D.x>0.f)+2u*uint(D.y>0.f)+4u*uint(D.z>0.f);
    return ((pixel>>2)*8u+octant)%cap;
}
inline bool hx_contact(uint pixel,thread const Ray *ray,uint cap,uint opts){
    if(!cap||!(ray->tmax>ray->tmin))return false;
    uint index=hx_index(pixel,ray->D,ray->self.light_prim,cap,opts);
    device atomic_uint *slot=(device atomic_uint *)&INTEGRATOR_STATE_ARRAY_WRITE(index,shadow_isect,0,object);
    uint hint=atomic_load_explicit(slot,memory_order_relaxed);
    if(hint==0xffffffffu)return false;
    int object=int(hint>>22),prim=int(hint&0x3fffffu);
    uint flags=kernel_data_fetch(object_flag,object);
    if((flags&SD_OBJECT_MOTION)||kernel_data_fetch(objects,object).primitive_type!=PRIMITIVE_TRIANGLE||
       (ray->self.object==object&&ray->self.prim==prim)||
       (ray->self.light_object==object&&ray->self.light_prim==prim))return false;
    uint3 ids=kernel_data_fetch(tri_vindex,prim);
    float3 a=kernel_data_fetch(tri_verts,ids.x);
    float3 b=kernel_data_fetch(tri_verts,ids.y);
    float3 c=kernel_data_fetch(tri_verts,ids.z);
    if(!(flags&SD_OBJECT_TRANSFORM_APPLIED)){
        Transform t=kernel_data_fetch(objects,object).tfm;
        a=transform_point(&t,a);b=transform_point(&t,b);c=transform_point(&t,c);
    }
    float pad=8e-6f*(1.f+length(a)+length(b)+length(c)+length(ray->P));
    return aspect_shifted(aspect_face(a,b,c),ray->P,ray->D,ray->tmin,ray->tmax,pad);
}
