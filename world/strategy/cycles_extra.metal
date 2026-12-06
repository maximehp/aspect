// Extra controls for the unchanged Cycles opaque path. Only the active
// leader obtains a fresh candidate. Every declined case keeps MetalRT.
inline bool aspect_shift_shadow(KernelGlobals kg,const thread Ray *ray,uint visibility,
                                thread bool &proved) {
    bool leader=simd_is_first(),blocked=false;
    int2 pair=int2(-1);
    if(leader)blocked=aspect_observe(kg,ray,visibility,pair);
    int2 key=simd_broadcast_first(pair);
    uint mask=simd_broadcast_first(visibility);
    proved=false;
    if(key.x>=0&&!(kernel_data.kernel_features & KERNEL_FEATURE_SHADOW_LINKING)){
        int object=key.x,prim=key.y;
        uint flags=kernel_data_fetch(object_flag,object);
        if(!(flags&SD_OBJECT_MOTION)&&kernel_data_fetch(objects,object).primitive_type==PRIMITIVE_TRIANGLE){
            float3 a={},b={},c={};
            AspectFace f={};float scale=0;
            if(!ASPECT_SHARE||leader){
                uint3 v=kernel_data_fetch(tri_vindex,prim);
                a=kernel_data_fetch(tri_verts,v.x);
                b=kernel_data_fetch(tri_verts,v.y);
                c=kernel_data_fetch(tri_verts,v.z);
                if(!(flags&SD_OBJECT_TRANSFORM_APPLIED)){
                    Transform t=kernel_data_fetch(objects,object).tfm;
                    a=transform_point(&t,a);b=transform_point(&t,b);c=transform_point(&t,c);
                }
                f=aspect_face(a,b,c);
                scale=1+length(a)+length(b)+length(c);
            }
            if(ASPECT_SHARE){
                f.a=simd_broadcast_first(f.a);
                f.e=simd_broadcast_first(f.e);
                f.f=simd_broadcast_first(f.f);
                f.n=simd_broadcast_first(f.n);
                scale=simd_broadcast_first(scale);
            }
            bool self=(ray->self.object==object&&ray->self.prim==prim)||
                      (ray->self.light_object==object&&ray->self.light_prim==prim);
            if(!leader&&!self&&mask==visibility){
                float pad=8e-6f*(scale+length(ray->P));
                if(ASPECT_SHARE)proved=aspect_shifted(f,ray->P,ray->D,ray->tmin,ray->tmax,pad);
                else{
                    // Conventional Moller-Trumbore, same distance and
                    // barycentric guards as the extracted contact test.
                    float3 p=cross(ray->D,f.f),x=ray->P-a,q=cross(x,f.e);
                    float det=dot(f.e,p),sgn=det<0?-1.f:1.f;
                    float u=sgn*dot(x,p),v=sgn*dot(ray->D,q),h=sgn*dot(f.f,q);
                    float eps=pad*(length(x)+length(f.e)+length(f.f)+pad)*length(ray->D);
                    float trim=pad*length(f.n);
                    proved=trim>0&&u>eps&&v>eps&&fabs(det)-u-v>eps&&
                           h>ray->tmin*fabs(det)+trim&&h+trim<ray->tmax*fabs(det);
                }
            }
        }
    }
    if(!leader)blocked=(!ASPECT_AUDIT&&proved)||scene_intersect_shadow(kg,ray,visibility);
    return blocked;
}
