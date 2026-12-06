// Only the pinned, opaque, black-world direct test. Host rejects any
// emission outside the two finite lamps. Retain all possible forward hits.
inline bool aspect_terminal_miss(IntegratorState state,int label) {
    const uint unsupported=KERNEL_FEATURE_VOLUME|KERNEL_FEATURE_SHADOW_CATCHER|
        KERNEL_FEATURE_AO|KERNEL_FEATURE_LIGHT_LINKING|KERNEL_FEATURE_SHADOW_LINKING|
        KERNEL_FEATURE_PATH_GUIDING|KERNEL_FEATURE_DENOISING;
    uint f=INTEGRATOR_STATE(state,path,flag);
    if(kernel_data.integrator.num_lights!=2||kernel_data.integrator.transparent_shadows||
       (kernel_data.kernel_features&unsupported)||!(label&LABEL_REFLECT)||
       !(f&PATH_RAY_TERMINATE_AFTER_TRANSPARENT)||(f&PATH_RAY_TRANSPARENT_BACKGROUND))return false;
    Ray ray;
    integrator_state_read_ray(state,&ray);
    // Test the same perpendicular residual as ray_sphere_intersect, using
    // the exact queued offset ray. Expand support near every possible tie.
    // Ignoring direction and interval here can only retain extra work.
    for(int i=0;i<2;i++){
        const device KernelLight *l=&kernel_data_fetch(lights,i);
        if(l->type!=LIGHT_POINT||!l->spot.is_sphere||!(l->spot.radius>0.f))return false;
        float3 x=l->co-ray.P;
        float3 e=x-dot(x,ray.D)*ray.D;
        float pad=.00001f*(1.f+reduce_max(fabs(ray.P))+reduce_max(fabs(float3(l->co))));
        float radius=l->spot.radius+pad;
        if(!(dot(e,e)>radius*radius))return false;
    }
    return true;
}
