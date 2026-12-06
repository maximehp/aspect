// Included in Cycles' existing Metal kernel context. No extra resources.
// The first active ray is already required. A hit proposes support only
// within this SIMD group and current launch. A miss supplies no support.
inline bool aspect_shadow(KernelGlobals kg, const thread Ray *ray, uint visibility,
                          thread bool &proved)
{
#if ASPECT_GROUP
    bool leader=simd_group_index==0;
#else
    bool leader=simd_is_first();
#endif
    int2 pair=int2(-1);
    bool blocked=false;
    if(leader)blocked=aspect_observe(kg,ray,visibility,pair);
#if ASPECT_GROUP
    proved=false;
    if(leader){
        // Select a real compatible blocker. A lane whose own ray missed
        // publishes the first successful peer instead. No history survives.
        uint votes=uint(ccl_gpu_ballot(pair.x>=0));
        uint owner=votes?ctz(votes):0u;
        int2 first=simd_shuffle(pair,ushort(owner));
        uint mask=simd_shuffle(visibility,ushort(owner));
        aspect_bank[simd_lane_index]=pair.x>=0?int4(pair,visibility,0):int4(first,mask,0);
        return blocked;
    }
    int4 hint=aspect_bank[simd_lane_index];
    int2 key=hint.xy;
    uint compatible=uint(hint.z);
#else
    int2 key=simd_broadcast_first(pair);
    uint compatible=simd_broadcast_first(visibility);
#endif
    proved=false;
    if(key.x>=0 && visibility==compatible &&
       !(kernel_data.kernel_features & KERNEL_FEATURE_SHADOW_LINKING)){
        int object=key.x,prim=key.y;
        uint flags=kernel_data_fetch(object_flag,object);
        if(!(flags & SD_OBJECT_MOTION) &&
           kernel_data_fetch(objects,object).primitive_type==PRIMITIVE_TRIANGLE){
            uint3 ids=kernel_data_fetch(tri_vindex,prim);
            float3 a=kernel_data_fetch(tri_verts,ids.x);
            float3 b=kernel_data_fetch(tri_verts,ids.y);
            float3 c=kernel_data_fetch(tri_verts,ids.z);
            if(!(flags & SD_OBJECT_TRANSFORM_APPLIED)){
                Transform t=kernel_data_fetch(objects,object).tfm;
                a=transform_point(&t,a);b=transform_point(&t,b);c=transform_point(&t,c);
            }
            AspectFace f=aspect_face(a,b,c);
            bool self=(ray->self.object==object&&ray->self.prim==prim) ||
                      (ray->self.light_object==object&&ray->self.light_prim==prim);
            float pad=8e-6f*(1+length(a)+length(b)+length(c)+length(ray->P));
            proved=!leader&&!self&&aspect_blocks(aspect_bind(f,ray->P,pad),ray->D,ray->tmin,ray->tmax);
        }
    }
    if(!leader)blocked=(!ASPECT_AUDIT&&proved)||scene_intersect_shadow(kg,ray,visibility);
    return blocked;
}
