// In the pinned opaque dispatch, ordinary self occupies the final
// shadow_isect slot. Reserve slot zero's first two integer arrays only
// during this opaque epoch. Compaction excludes this slot. Reset
// sets capacity and initializes every usable proposal before shading.
bool proved=false,opaque_hit=false;
uint mask=visibility&opaque_mask;
uint capacity=aspect_epoch()?uint(INTEGRATOR_STATE_ARRAY(0,shadow_isect,0,prim)):0u;
if(mask!=PATH_RAY_SHADOW_OPAQUE||!capacity||
   (kernel_data.kernel_features & KERNEL_FEATURE_SHADOW_LINKING)){
    opaque_hit=scene_intersect_shadow(kg,ray,mask);
}else{
    uint pixel=INTEGRATOR_STATE(state,shadow_path,render_pixel_index);
    uint octant=uint(ray->D.x>0)+2*uint(ray->D.y>0)+4*uint(ray->D.z>0);
    uint index=((pixel>>2)*8u+octant)%capacity;
    device atomic_uint *slot=(device atomic_uint *)&INTEGRATOR_STATE_ARRAY_WRITE(index,shadow_isect,0,object);
    uint hint=atomic_load_explicit(slot,memory_order_relaxed);
    if(hint!=0xffffffffu){
        int object=int(hint>>22),prim=int(hint&0x3fffffu);
        uint flags=kernel_data_fetch(object_flag,object);
        if(!(flags&SD_OBJECT_MOTION)&&kernel_data_fetch(objects,object).primitive_type==PRIMITIVE_TRIANGLE&&
           !(ray->self.object==object&&ray->self.prim==prim)&&
           !(ray->self.light_object==object&&ray->self.light_prim==prim)){
            uint3 ids=kernel_data_fetch(tri_vindex,prim);
            float3 a=kernel_data_fetch(tri_verts,ids.x);
            float3 b=kernel_data_fetch(tri_verts,ids.y);
            float3 c=kernel_data_fetch(tri_verts,ids.z);
            if(!(flags&SD_OBJECT_TRANSFORM_APPLIED)){
                Transform t=kernel_data_fetch(objects,object).tfm;
                a=transform_point(&t,a);b=transform_point(&t,b);c=transform_point(&t,c);
            }
            AspectFace f=aspect_face(a,b,c);
            float pad=8e-6f*(1+length(a)+length(b)+length(c)+length(ray->P));
#if ASPECT_SPATIAL_RAW
            float3 p=cross(ray->D,f.f),x=ray->P-a,q=cross(x,f.e);
            float det=dot(f.e,p),sgn=det<0?-1.f:1.f;
            float u=sgn*dot(x,p),v=sgn*dot(ray->D,q),h=sgn*dot(f.f,q);
            float eps=pad*(length(x)+length(f.e)+length(f.f)+pad)*length(ray->D);
            float trim=pad*length(f.n);
            proved=trim>0&&u>eps&&v>eps&&fabs(det)-u-v>eps&&
                   h>ray->tmin*fabs(det)+trim&&h+trim<ray->tmax*fabs(det);
#else
            proved=aspect_shifted(f,ray->P,ray->D,ray->tmin,ray->tmax,pad);
#endif
            // WITNESS
        }
    }
    if(proved&&!ASPECT_AUDIT)opaque_hit=true;
    else{
        int2 key=int2(-1);
        opaque_hit=aspect_observe(kg,ray,mask,key);
        if(!proved&&uint(key.x)<1024&&uint(key.y)<4194304)
            atomic_store_explicit(slot,(uint(key.x)<<22)|uint(key.y),memory_order_relaxed);
    }
}
