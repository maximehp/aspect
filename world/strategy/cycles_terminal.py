"""Direct-only conventional forward cull and conditional angular variants.
Apply to private Blender 4.5.2 source copies only. Preserve upstream notices.
"""
from cycles_patch import replace,here,spatial
names=['angular','arc','halfarc','redraw','importance','polynomial','sobol','queue',
       'whole','admission','sign','halfzero','single','center','learn','mixed','learnoff','learncount']
def terminal(k):
    p=k/'integrator/shade_surface.h'
    source=p.read_text()
    hook='#ifdef __METALRT__\n'+(here/'cycles_terminal.metal').read_text()+'\n#endif\n'
    key='template<uint node_feature_mask = KERNEL_FEATURE_NODE_MASK_SURFACE & ~KERNEL_FEATURE_NODE_RAYTRACE,\n         DeviceKernel current_kernel = DEVICE_KERNEL_INTEGRATOR_SHADE_SURFACE>'
    source=replace(source,key,hook+key)
    key='  if (continue_path_label == LABEL_NONE) {'
    p.write_text(replace(source,key,'''  if (continue_path_label == LABEL_NONE
#ifdef __METALRT__
      ||aspect_terminal_miss(state,continue_path_label)
#endif
      ) {'''))
    p=k/'device/metal/bvh.h'
    p.write_text(p.read_text()+'\n#define ASPECT_POSITIVE_OVERLAY 1\n')
def install(d,kind):
    k=d/'source/kernel'
    if kind=='forward':return terminal(k)
    if kind not in names:raise ValueError(kind)
    spatial(d,'spatial')
    terminal(k)
    p=k/'device/gpu/kernel.h'
    m='      if(state<cap)INTEGRATOR_STATE_ARRAY_WRITE(state,shadow_isect,0,object)=-1;'
    p.write_text(replace(p.read_text(),m,m+'\n      if(state>0&&state<cap)INTEGRATOR_STATE_ARRAY_WRITE(state,shadow_isect,0,prim)=0;'))
    p=k/'integrator/intersect_shadow.h' ;s=p.read_text()
    a=s.index('#ifdef __METALRT__\ninline bool aspect_epoch')
    j=s.index('ccl_device bool integrate_intersect_shadow_opaque(',a)
    epoch=s[a:j]
    s=s[:a]+s[j:]
    a=s.index('#define ASPECT_SPATIAL_RAW ')
    b=s.index('#else\n  const bool opaque_hit = scene_intersect_shadow',a)
    p.write_text(s[:a]+'''  bool opaque_hit;
  if(aspect_epoch()&&uint(ray->self.light_prim)<2u){
    int2 pair=int2(-1);
    opaque_hit=aspect_observe(kg,ray,visibility & opaque_mask,pair);
    if(kernel_data_fetch(lights,0).max_bounces>=315)
      lens_learn(INTEGRATOR_STATE(state,shadow_path,render_pixel_index),ray->self.light_prim,ray->P,ray->D,opaque_hit);
    if(opaque_hit&&uint(pair.x)<1024u&&uint(pair.y)<4194304u){
      uint cap=uint(INTEGRATOR_STATE_ARRAY(0,shadow_isect,0,prim));
      if(cap){
        uint pixel=INTEGRATOR_STATE(state,shadow_path,render_pixel_index);
        uint index=lens_index(pixel,ray->self.light_prim,cap);
        device atomic_uint *slot=(device atomic_uint *)&INTEGRATOR_STATE_ARRAY_WRITE(index,shadow_isect,0,object);
        atomic_store_explicit(slot,(uint(pair.x)<<22)|uint(pair.y),memory_order_relaxed);
      }
    }
  }else opaque_hit=scene_intersect_shadow(kg,ray,visibility & opaque_mask);
'''+s[b:])
    sdk=here.parents[1]/'sdk/include/aspect'
    lens=(sdk/'lens.h').read_text()
    poly=lens.replace('ASPECT_LENS_H','ASPECT_SECOND_LENS_H').replace('aspect_','aspect_poly_')
    src=epoch+'\n#ifdef __METALRT__\n'+(sdk/'radiance.h').read_text()+lens
    src+='\n#define ASPECT_LENS_POLYNOMIAL\n'+poly+(here/'cycles_lens.metal').read_text()+'\n#endif\n'
    p=k/'integrator/shade_surface.h';s=p.read_text()
    s=replace(s,'CCL_NAMESPACE_BEGIN','CCL_NAMESPACE_BEGIN\n'+src)
    a=s.index('    integrate_surface_direct_light(KernelGlobals')
    b=s.index('const ccl_private RNGState *rng_state)',a)
    s=s[:b]+'ccl_global float *render_buffer, '+s[b:]
    s=replace(s,'integrate_surface_direct_light<node_feature_mask>(kg, state, &sd, &rng_state);',
                'integrate_surface_direct_light<node_feature_mask>(kg, state, &sd, render_buffer, &rng_state);')
    marker='  /* Sample position on a light. */'
    s=replace(s,marker,'  float positive_gain=1.f;\n'+marker)
    marker='    if (!light_sample_from_position(kg,'
    s=replace(s,marker,'''#ifdef __METALRT__
    if(aspect_epoch()&&kernel_data.integrator.num_lights==2&&kernel_data.integrator.use_light_tree&&
       bounce==0&&(path_flag&PATH_RAY_CAMERA)){
        if(!lens_sample(kg,state,sd,rand_light,light_link_receiver_nee(kg,sd),bounce,path_flag,
                        &ls,render_buffer,positive_gain))return;
    }else
#endif
'''+marker)
    p.write_text(replace(s,'&ray, bsdf_eval_sum(&bsdf_eval), ls.group, mnee_vertex_count);',
                          '&ray, positive_gain*bsdf_eval_sum(&bsdf_eval), ls.group, mnee_vertex_count);'))
    p=k/'film/light_passes.h';s=p.read_text()
    a=s.index('{',s.index('ccl_device_inline void film_write_combined_pass('))+1
    p.write_text(s[:a]+'''
#ifdef __METALRT__
    if(kernel_data.integrator.num_lights==2){
        int mode=int(kernel_data_fetch(lights,0).max_bounces);
        if(mode==310||mode==311||mode==318)return;
    }
#endif
'''+s[a:])

def audit(d):
    """Fixed-count only. Count real queued omissions, retaining stock continuation."""
    terminal(d/'source/kernel')
    k=d/'source/kernel'
    p=k/'integrator/shade_surface.h'
    p.write_text(replace(p.read_text(),'''  if (continue_path_label == LABEL_NONE
#ifdef __METALRT__
      ||aspect_terminal_miss(state,continue_path_label)
#endif
      ) {''','''#ifdef __METALRT__
  if(continue_path_label!=LABEL_NONE&&aspect_terminal_miss(state,continue_path_label)){
    Ray queued;
    integrator_state_read_ray(state,&queued);
    float t0,t1;
    bool h0=point_light_intersect(&kernel_data_fetch(lights,0),&queued,&t0);
    bool h1=point_light_intersect(&kernel_data_fetch(lights,1),&queued,&t1);
    device float *buf=film_pass_pixel_render_buffer(kg,state,render_buffer);
    film_write_pass_spectrum(buf+kernel_data.film.pass_combined,float3(1,h0,h1));
  }
#endif
  if (continue_path_label == LABEL_NONE) {'''))
    p=k/'film/light_passes.h';s=p.read_text()
    for name in ('film_write_combined_pass','film_write_combined_transparent_pass'):
        a=s.index('{',s.index('ccl_device_inline void '+name+'('))+1
        s=s[:a]+'\n  return;\n'+s[a:]
    p.write_text(s)
