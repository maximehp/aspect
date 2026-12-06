"""Patch only a disposable copy of Blender 4.5.2's installed kernel tree."""
# Patch anchors and the temporary derived code refer to Blender 4.5.2.
# Upstream kernel files carry Blender Foundation notices (2011–2022 or
# 2021–2022) and Apache-2.0 terms. Preserve them. Do not distribute the
# modified tree as part of the standalone component. See CYCLES_CONTACT.md.
from pathlib import Path
here=Path(__file__).resolve().parent
def replace(s,k,v):
    if s.count(k)!=1:raise ValueError('Cycles source mismatch: '+k)
    return s.replace(k,v)
def patch(d,kind):
    if kind=='stock':return
    group=kind.startswith('group')
    audit=kind.endswith('audit')
    k=d/'source/kernel'
    if group:group_patch(k)
    p=k/'device/metal/bvh.h';s=p.read_text()
    i=s.index('ccl_device_intersect bool scene_intersect_shadow(')
    j=s.index('#ifdef __BVH_LOCAL__',i)
    observe=s[i:j].replace('scene_intersect_shadow(','aspect_observe(').replace('const uint visibility)','const uint visibility, thread int2 &key)')
    observe=replace(observe,'  return (intersection.type != intersection_type::none);','''  if(intersection.type==intersection_type::triangle)
    key=int2(intersection.instance_id,intersection.primitive_id+intersection.user_instance_id);
  return (intersection.type != intersection_type::none);''')
    sdk=(here.parents[1]/'sdk/include/aspect/contact.h').read_text()
    p.write_text(s[:j]+'\n#define ASPECT_AUDIT '+str(int(audit))+'\n#define ASPECT_GROUP '+str(int(group))+'\n'+sdk+observe+(here/'cycles_contact.metal').read_text()+s[j:])
    p=k/'integrator/intersect_shadow.h';s=p.read_text()
    s=replace(s,'  const bool opaque_hit = scene_intersect_shadow(kg, ray, visibility & opaque_mask);','''#ifdef __METALRT__
  bool proved=false;
  const bool opaque_hit=aspect_shadow(kg,ray,visibility & opaque_mask,proved);
#  if ASPECT_AUDIT
  INTEGRATOR_STATE_WRITE(state,shadow_path,throughput)=make_float3(1.f,float(proved),float(proved&&!opaque_hit));
  INTEGRATOR_STATE_WRITE(state,shadow_path,num_hits)=0;
  return false;
#  endif
#else
  const bool opaque_hit = scene_intersect_shadow(kg, ray, visibility & opaque_mask);
#endif''')
    p.write_text(s)
    if audit:
        p=k/'film/light_passes.h';s=p.read_text().replace('if (kernel_data.film.light_pass_flag & PASSMASK(COMBINED)) {','if (false) {')
        p.write_text(s)
        p=k/'integrator/shade_shadow.h';s=p.read_text()
        key='  PROFILING_INIT(kg, PROFILING_SHADE_SHADOW_SETUP);'
        p.write_text(replace(s,key,key+'''
#ifdef __METALRT__
  ccl_global float *pixel=film_pass_pixel_render_buffer_shadow(kg,state,render_buffer);
  film_write_pass_spectrum(pixel+kernel_data.film.pass_combined,INTEGRATOR_STATE(state,shadow_path,throughput));
  integrator_shadow_path_terminate(kg,state,DEVICE_KERNEL_INTEGRATOR_SHADE_SHADOW);
  return;
#endif'''))

def group_patch(k):
    p=k/'device/metal/context_begin.h'
    key='    constant KernelParamsMetal &launch_params_metal;'
    p.write_text(replace(p.read_text(),key,'    threadgroup int4 *aspect_bank;\n'+key))
    p=k/'device/metal/compat.h';s=p.read_text()
    a=s.index('#define ccl_gpu_kernel_signature(name, ...)')
    b=s.index('\n#else',a)
    macro=s[a:b].replace('ccl_gpu_kernel_signature','aspect_signature')
    macro=replace(macro,'params_struct->run(context, threadgroup_array);',
                  'threadgroup int4 bank[32]; context.aspect_bank=bank; params_struct->run(context, threadgroup_array);')
    p.write_text(s[:b]+'\n'+macro+s[b:])
    p=k/'device/gpu/kernel.h';s=p.read_text()
    i=s.index('    ccl_gpu_kernel_signature(integrator_intersect_shadow,')
    j=s.index('  if (ccl_gpu_kernel_within_bounds(',i)
    e=s.index('\n}',j)
    sig=s[i:j].replace('ccl_gpu_kernel_signature','aspect_signature')
    # All lanes reach the same barrier, including the final partial group.
    body='''  if(simd_group_index==0)context.aspect_bank[simd_lane_index]=int4(-1);
  if(simd_group_index==0){
'''+s[j:e]+'''
  }
  threadgroup_barrier(mem_flags::mem_threadgroup);
  if(simd_group_index!=0){
'''+s[j:e]+'''
  }'''
    p.write_text(s[:i]+sig+body+s[e:])

def install(d,kind):
    if kind in ('spatial','spatialaudit','rawslot'):return spatial(d,kind)
    if kind not in ('shift','shiftaudit','ordinary','harvest'):
        if kind not in ('stock','simd','group','audit','groupaudit'):raise ValueError(kind)
        return patch(d,kind)
    patch(d,'audit' if kind.endswith('audit') else 'simd')
    k=d/'source/kernel'
    p=k/'integrator/intersect_shadow.h';s=p.read_text()
    if kind=='harvest':
        # The opaque branch has no transparent isects to consume. Keep
        # self (last slot) untouched. Observable stores price exporting
        # the broadcast pair, including two extra ints per logical ray.
        p.write_text(replace(s,'  const bool opaque_hit=aspect_shadow(kg,ray,visibility & opaque_mask,proved);','''  int2 pair=int2(-1);
  bool leader=simd_is_first();
  bool opaque_hit=false;
  if(leader)opaque_hit=aspect_observe(kg,ray,visibility & opaque_mask,pair);
  pair=simd_broadcast_first(pair);
  INTEGRATOR_STATE_ARRAY_WRITE(state,shadow_isect,0,object)=pair.x;
  INTEGRATOR_STATE_ARRAY_WRITE(state,shadow_isect,0,prim)=pair.y;
  if(!leader)opaque_hit=scene_intersect_shadow(kg,ray,visibility & opaque_mask);'''))
        return
    p.write_text(replace(s,'opaque_hit=aspect_shadow(','opaque_hit=aspect_shift_shadow('))
    p=k/'device/metal/bvh.h';s=p.read_text()
    a=s.index('// Included in Cycles')
    b=s.index('#ifdef __BVH_LOCAL__',a)
    sdk=(here.parents[1]/'sdk/include/aspect/shifted.h').read_text()
    p.write_text(s[:a]+sdk+'\n#define ASPECT_SHARE '+str(int(kind!='ordinary'))+'\n'+
                 (here/'cycles_extra.metal').read_text()+s[b:])

def witnesses(d,local=False):
    """One-path opaque diagnostic only. Export a strided set of real segments."""
    install(d,'spatialaudit' if local else 'shiftaudit')
    k=d/'source/kernel'
    if not local:
        p=k/'device/metal/bvh.h';s=p.read_text()
        s=replace(s,'thread bool &proved)','thread bool &proved,thread float3 *face)')
        s=replace(s,'scale=simd_broadcast_first(scale);','''scale=simd_broadcast_first(scale);
                face[0]=f.a;
                face[1]=simd_broadcast_first(b);
                face[2]=simd_broadcast_first(c);''')
        p.write_text(s)
    p=k/'integrator/intersect_shadow.h';s=p.read_text()
    if local:
        s=replace(s,'// WITNESS','face[0]=a;face[1]=b;face[2]=c;')
        s=replace(s,'bool proved=false,opaque_hit=false;','float3 face[3]={};bool proved=false,opaque_hit=false;')
    else:
        s=replace(s,'  const bool opaque_hit=aspect_shift_shadow(kg,ray,visibility & opaque_mask,proved);','''  float3 face[3]={};
  const bool opaque_hit=aspect_shift_shadow(kg,ray,visibility & opaque_mask,proved,face);''')
    marker='#  if ASPECT_AUDIT'
    capture='''  if(proved){
    float3 block[6]={make_float3(float(opaque_hit),ray->tmin,ray->tmax),ray->P,ray->D,face[0],face[1],face[2]};
    for(int j=0;j<3;j++){
      INTEGRATOR_STATE_ARRAY_WRITE(state,shadow_isect,j,t)=block[2*j].x;
      INTEGRATOR_STATE_ARRAY_WRITE(state,shadow_isect,j,u)=block[2*j].y;
      INTEGRATOR_STATE_ARRAY_WRITE(state,shadow_isect,j,v)=block[2*j].z;
      INTEGRATOR_STATE_ARRAY_WRITE(state,shadow_isect,j,object)=as_type<int>(block[2*j+1].x);
      INTEGRATOR_STATE_ARRAY_WRITE(state,shadow_isect,j,prim)=as_type<int>(block[2*j+1].y);
      INTEGRATOR_STATE_ARRAY_WRITE(state,shadow_isect,j,type)=as_type<int>(block[2*j+1].z);
    }
  }'''
    s=replace(s,marker,marker+'\n'+capture if local else capture+'\n'+marker)
    if local:s=s.replace('state,shadow_isect,j,','state,shadow_isect,j+1,')
    p.write_text(s)
    p=k/'integrator/shade_shadow.h';s=p.read_text()
    p.write_text(replace(s,'  film_write_pass_spectrum(pixel+kernel_data.film.pass_combined,INTEGRATOR_STATE(state,shadow_path,throughput));','''  // The selected index is >=7. Write backwards at most six pixels.
  // Blocks never overlap. Full rows and the configured tiles align to eight.
  if((INTEGRATOR_STATE(state,shadow_path,render_pixel_index)&7u)==7u &&
      INTEGRATOR_STATE(state,shadow_path,throughput).y>0){
    pixel+=kernel_data.film.pass_combined;
    int stride=kernel_data.film.pass_stride;
    film_write_pass_spectrum(pixel,make_float3(1.f,2.f,3.f));
    for(int j=0;j<3;j++){
      float3 a=make_float3(INTEGRATOR_STATE_ARRAY(state,shadow_isect,j,t),
                          INTEGRATOR_STATE_ARRAY(state,shadow_isect,j,u),
                          INTEGRATOR_STATE_ARRAY(state,shadow_isect,j,v));
      float3 b=as_type<float3>(int3(INTEGRATOR_STATE_ARRAY(state,shadow_isect,j,object),
                                   INTEGRATOR_STATE_ARRAY(state,shadow_isect,j,prim),
                                   INTEGRATOR_STATE_ARRAY(state,shadow_isect,j,type)));
      film_write_pass_spectrum(pixel-(1+2*j)*stride,a);
      film_write_pass_spectrum(pixel-(2+2*j)*stride,b);
    }
  }'''))
    if local:p.write_text(p.read_text().replace('state,shadow_isect,j,','state,shadow_isect,j+1,'))

def spatial(d,kind):
    patch(d,'audit' if kind.endswith('audit') else 'simd')
    k=d/'source/kernel'
    p=k/'device/gpu/kernel.h';s=p.read_text()
    marker='    INTEGRATOR_STATE_WRITE(state, shadow_path, queued_kernel) = 0;'
    p.write_text(replace(s,marker,marker+'''
#ifdef __METALRT__
    if(ccl_gpu_kernel_call(aspect_epoch())){
      int cap=min(num_states,1048576);
      if(state==0)INTEGRATOR_STATE_ARRAY_WRITE(0,shadow_isect,0,prim)=cap;
      if(state<cap)INTEGRATOR_STATE_ARRAY_WRITE(state,shadow_isect,0,object)=-1;
    }
#endif'''))
    p=k/'device/metal/bvh.h';s=p.read_text()
    a=s.index('// Included in Cycles');b=s.index('#ifdef __BVH_LOCAL__',a)
    sdk=(here.parents[1]/'sdk/include/aspect/shifted.h').read_text()
    p.write_text(s[:a]+sdk+'\n'+s[b:])
    p=k/'integrator/intersect_shadow.h';s=p.read_text()
    s=replace(s,'ccl_device bool integrate_intersect_shadow_opaque(','''#ifdef __METALRT__
inline bool aspect_epoch(){
    return (kernel_data.kernel_features&KERNEL_FEATURE_PATH_TRACING)&&
           !(kernel_data.kernel_features&KERNEL_FEATURE_SHADOW_LINKING)&&
           !kernel_data.integrator.transparent_shadows;
}
#endif
ccl_device bool integrate_intersect_shadow_opaque(''')
    a=s.index('  bool proved=false;');b=s.index('#  if ASPECT_AUDIT',a)
    p.write_text(s[:a]+'#define ASPECT_SPATIAL_RAW '+str(int(kind=='rawslot'))+'\n'+
                 (here/'cycles_spatial.metal').read_text()+s[b:])

    # The state copier expands the shadow layout in a do/while over
    # array indices. Bypass slot zero entirely on the opaque path.
    p=k/'integrator/state_util.h';s=p.read_text()
    a=s.index('ccl_device_inline void integrator_shadow_state_copy_only(')
    marker='#  include "kernel/integrator/shadow_state_template.h"'
    p.write_text(s[:a]+replace(s[a:],marker,
        '#  define ASPECT_COMPACT_COPY 1\n'+marker+'\n#  undef ASPECT_COMPACT_COPY'))
    p=k/'integrator/shadow_state_template.h';marker='KERNEL_STRUCT_BEGIN(shadow_isect)'
    p.write_text(replace(p.read_text(),marker,marker+'''
#if defined(ASPECT_COMPACT_COPY) && defined(__METALRT__)
if(index==0&&!kernel_data.integrator.transparent_shadows)index=1;
#endif'''))
