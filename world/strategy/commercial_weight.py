"""Replay actual selected light and continuation weights with a second graph.

Only the checked opaque direct workload. Integer fields replace the combined
film. No such instrumentation is used for timings or image comparisons.
"""
from cycles_patch import here,replace
from pathlib import Path
import commercial_patch as cp
import hostexec_patch as hx
import cycles_terminal as terminal
import numpy as np
from native_host import need

modes=('paired','same','oldpair')
def install(base,mode):
    k=base/'source/kernel'
    legacy=mode=='oldpair'
    p=k/'device/metal/context_begin.h'
    key='    constant KernelParamsMetal &launch_params_metal;'
    p.write_text(replace(p.read_text(),key,key+'\n    bool standard=false,cm_drop=false,cm_diff=false;'))
    if legacy:
        hx.install(base,'fused')
        p=k/'svm/svm.h'
        key='      hx=int(object_pass_id(kg,sd->object));'
        p.write_text(replace(p.read_text(),key,key.replace('hx=int','hx=standard?0:int')))
        p=k/'integrator/shade_surface.h'
        p.write_text(replace(p.read_text(),'if(hx_accept(proposal!=0,hxopt))return LABEL_NONE;',
                             'cm_drop=hx_accept(proposal!=0,hxopt);'))
    else:
        terminal.terminal(k)
        cp.early(k)
        p=k/'integrator/surface_shader.h'
        p.write_text(replace(p.read_text(),'      *pdf=0.f;\n      return LABEL_NONE;',
                             '      if(!standard)cm_drop=true;'))
        p=k/'svm/closure.h';s=p.read_text()
        derived=cp.specialize(s)
        i=derived.index('template<uint node_feature_mask, ShaderType shader_type>')
        j=derived.index('ccl_device_inline void svm_alloc_closure_volume_scatter',i)
        alt=replace(derived[i:j],'    svm_node_closure_bsdf(','    cm_compiled(')
        key='  uint type;\n  uint param1_offset;'
        s=s[:i]+alt+replace(s[i:],key,'''  if(!standard)return cm_compiled<node_feature_mask,shader_type>(
             kg,sd,stack,closure_weight,node,path_flag,offset);
'''+key)
        p.write_text(s)
    hx.blank_film(k)
    p=k/'integrator/shade_shadow.h'
    key='  PROFILING_INIT(kg, PROFILING_SHADE_SHADOW_SETUP);'
    p.write_text(replace(p.read_text(),key,key+'''
    ccl_global float *pixel=film_pass_pixel_render_buffer_shadow(kg,state,render_buffer);
    film_write_pass_spectrum(pixel+kernel_data.film.pass_combined,
                             INTEGRATOR_STATE(state,shadow_path,throughput));
    integrator_shadow_path_terminate(kg,state,DEVICE_KERNEL_INTEGRATOR_SHADE_SHADOW);
    return;
'''))
    p=k/'integrator/shade_surface.h'
    s=replace(p.read_text(),'CCL_NAMESPACE_BEGIN','CCL_NAMESPACE_BEGIN\n'+(here/'hostexec_check.metal').read_text())
    for name in ('integrate_surface_direct_light','integrate_surface_bsdf_bssrdf_bounce'):
        i=s.index(name+'(\n') if name.endswith('bounce') else s.index(name+'(KernelGlobals')
        j=s.index('const ccl_private RNGState *rng_state)',i)
        s=s[:j]+'ccl_private ShaderData *alt,device float *out, '+s[j:]
    for name in ('integrate_surface_direct_light<node_feature_mask>','integrate_surface_bsdf_bssrdf_bounce'):
        s=replace(s,name+'(kg, state, &sd, &rng_state)',name+'(kg, state, &sd, &alt, out, &rng_state)')
    key='  PROFILING_SHADER(sd.object, sd.shader);'
    s=replace(s,key,key+'''
  ShaderData alt;
  integrate_surface_shader_setup(kg,state,&alt);
  device float *out=film_pass_pixel_render_buffer(kg,state,render_buffer)+kernel_data.film.pass_combined;
  standard=kernel_data_fetch(lights,0).max_bounces==1023.f;
  cm_drop=false;
''')
    key='      surface_shader_eval<node_feature_mask>(kg, state, &sd, render_buffer, path_flag);'
    s=replace(s,key,key+'''
      standard=true;
      surface_shader_eval<node_feature_mask>(kg,state,&alt,render_buffer,path_flag);
      standard=false;
      bool flag=sd.flag!=alt.flag;
      bool exact=sd.num_closure==alt.num_closure;
      bool close=exact;
      for(int j=0;j<min(sd.num_closure,alt.num_closure);j++){
          HxOptical a=hx_read(&sd.closure[j]),b=hx_read(&alt.closure[j]);
          exact&=hx_near(a,b,0.f);close&=hx_near(a,b,1.e-6f);
      }
      film_write_pass_spectrum(out,float3(1+32*int(flag)+1024*int(!exact)+32768*int(!close),0.f,0.f));
''')
    key='      surface_shader_prepare_closures(kg, state, &sd, path_flag);'
    s=replace(s,key,key+'\n      surface_shader_prepare_closures(kg,state,&alt,path_flag);')
    key='    bsdf_eval_mul(&bsdf_eval, light_eval / ls.pdf * mis_weight);'
    s=replace(s,key,key+'''
    BsdfEval test;
    float p=surface_shader_bsdf_eval(kg,state,alt,ls.D,&test,ls.shader);
    float m=light_sample_mis_weight_nee(kg,ls.pdf,p);
    bsdf_eval_mul(&test,light_eval/ls.pdf*m);
    float delta=max(fabs(p-bsdf_pdf),reduce_max(fabs(bsdf_eval_sum(&test)-bsdf_eval_sum(&bsdf_eval))));
    cm_diff=delta!=0.f;
    film_write_pass_spectrum(out,float3(0.f,1+32*int(cm_diff)+1024*int(delta>1.e-6f),0.f));
''')
    key='  INTEGRATOR_STATE_WRITE(shadow_state, shadow_path, flag) = shadow_flag;'
    s=s.replace(key,key+'''
  INTEGRATOR_STATE_WRITE(shadow_state,shadow_path,throughput)=float3(0.f,cm_diff?32768.f:0.f,0.f);
''',1)
    key='    if (bsdf_pdf == 0.0f || bsdf_eval_is_zero(&bsdf_eval)) {'
    i=s.rindex(key,0,s.index('    mis_pdf = bsdf_pdf;'))
    s=s[:i]+'''
    float3 u=path_state_rng_3D(kg,rng_state,PRNG_SURFACE_BSDF);
    float diff=1.f;
    if((alt->flag&SD_BSDF)&&alt->num_closure>0){
        const thread ShaderClosure *q=surface_shader_bsdf_bssrdf_pick(alt,&u);
        BsdfEval test;
        float3 w;float p,eta;float2 rough;
        standard=true;
        int lab=surface_shader_bsdf_sample_closure(kg,alt,q,
                INTEGRATOR_STATE(state,path,flag),u,&test,&w,&p,&rough,&eta);
        standard=false;
        bool a=bsdf_pdf!=0.f&&!bsdf_eval_is_zero(&bsdf_eval);
        bool b=p!=0.f&&!bsdf_eval_is_zero(&test);
        if(!a&&!b)diff=0.f;
        else if(a&&b&&lab==label)diff=max(max(fabs(p-bsdf_pdf),reduce_max(fabs(w-bsdf_wo))),
                  reduce_max(fabs(bsdf_eval_sum(&test)/p-bsdf_eval_sum(&bsdf_eval)/bsdf_pdf)));
    }
    film_write_pass_spectrum(out,float3(0.f,0.f,int(cm_drop)+1024*int(diff!=0.f)+32768*int(diff>1.e-6f)));
''' +s[i:]
    key='  if (continue_path_label == LABEL_NONE'
    s=replace(s,key,'''  if(cm_drop&&continue_path_label!=LABEL_NONE){
      Ray queued;
      integrator_state_read_ray(state,&queued);
      float t0,t1;
      bool lost=point_light_intersect(&kernel_data_fetch(lights,0),&queued,&t0)||
                point_light_intersect(&kernel_data_fetch(lights,1),&queued,&t1);
      if(lost)film_write_pass_spectrum(film_pass_pixel_render_buffer(kg,state,render_buffer)+kernel_data.film.pass_combined,
                                      float3(0.f,0.f,32.f));
  }
'''+key)
    p.write_text(s)

def check(r,z,level):
    n=int(level);need(n in (1,2,4,8),'base32 exact packed range')
    z*=n
    need(np.all((z>=0)&(z<=1048575)) and np.max(abs(z-np.rint(z)))<.01,'integer film')
    v=np.rint(z).astype('int32')
    for i,names in enumerate(('arrivals flagMismatch closureDiff closureLarge',
                              'direct directDiff directLarge visibleDiff',
                              'omitted lost continuationDiff continuationLarge')):
        for j,name in enumerate(names.split()):
            r[name]=np.sum(v[...,i]//32**j%32,dtype=np.int64)
    need(r['arrivals']>0 and r['direct']>0 and r['omitted']>0,'missing work')
    print({k:v for k,v in r.items() if k!='specialized'},flush=True)
