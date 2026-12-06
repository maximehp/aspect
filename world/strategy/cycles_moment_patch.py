"""Private overlays only. Blender 4.5.2 kernel anchors and derived edits
retain upstream Apache-2.0 notices. See CYCLES_POSITIVE.md.
"""
import cycles_terminal as terminal
from cycles_patch import replace,here,spatial

modes=['thin','total','pick','safe','frozen','flip','random','sum','less','guide','branch','diskbranch','defaultbranch','fast','proposal','checkpdf','checkpick','checksum','checktotal','cold','shrink']
def install(d,kind):
    if kind in ('stock','disk','legacy'):return
    if kind=='spatial':return spatial(d,kind)
    if kind=='guardcheck':return terminal.audit(d)
    if kind not in modes:return terminal.install(d,kind)
    k=d/'source/kernel'
    originals={t:(k/t).read_text() for t in ('integrator/intersect_shadow.h','device/metal/bvh.h')}
    # Reuse the reviewed opaque-only storage, reset and compaction exclusion.
    spatial(d,'spatial')
    p=k/'device/gpu/kernel.h'
    p.write_text(replace(p.read_text(),'state,shadow_isect,0,object)=-1','state,shadow_isect,0,object)=0'))
    sdk=(here.parents[1]/'sdk/include/aspect/radiance.h').read_text()
    src=sdk+(here/'cycles_positive.metal').read_text()
    p=k/'device/metal/bvh.h'
    p.write_text(originals['device/metal/bvh.h']+'\n#define ASPECT_POSITIVE_OVERLAY 1\n')
    p=k/'integrator/intersect_shadow.h'
    epoch=p.read_text().split('inline bool aspect_epoch(){',1)[1].split('#endif',1)[0]
    s=originals['integrator/intersect_shadow.h']
    marker='ccl_device bool integrate_intersect_shadow_opaque('
    helpers='#ifdef __METALRT__\ninline bool aspect_epoch(){'+epoch+src+'\n#endif\n'
    m='  const bool opaque_hit = scene_intersect_shadow(kg, ray, visibility & opaque_mask);'
    s=replace(s,m,m+'''
#ifdef __METALRT__
  if(aspect_epoch()&&uint(ray->self.light_prim)<2u){
    uint cap=uint(INTEGRATOR_STATE_ARRAY(0,shadow_isect,0,prim));
    if(cap){
      uint pixel=INTEGRATOR_STATE(state,shadow_path,render_pixel_index);
      uint index=positive_bucket(pixel,ray->self.light_prim,cap);
      device atomic_uint *slot=(device atomic_uint *)&INTEGRATOR_STATE_ARRAY_WRITE(index,shadow_isect,0,object);
      uint old=atomic_load_explicit(slot,memory_order_relaxed);
      uint h=((old?old:1u)<<1)|uint(!opaque_hit);
      atomic_store_explicit(slot,(h>=16u)?(16u|(h&15u)):h,memory_order_relaxed);
    }
  }
#endif''')
    p.write_text(s)
    p=k/'integrator/shade_surface.h'
    s=p.read_text()
    s=replace(s,'CCL_NAMESPACE_BEGIN','CCL_NAMESPACE_BEGIN\n'+helpers)
    a=s.index('    integrate_surface_direct_light(KernelGlobals')
    b=s.index('const ccl_private RNGState *rng_state)',a)
    s=s[:b]+'ccl_global float *render_buffer, '+s[b:]
    s=replace(s,'integrate_surface_direct_light<node_feature_mask>(kg, state, &sd, &rng_state);',
                'integrate_surface_direct_light<node_feature_mask>(kg, state, &sd, render_buffer, &rng_state);')
    marker='  /* Sample position on a light. */'
    s=replace(s,marker,'''  float positive_gain=1.f;
#ifdef __METALRT__
  const bool eligible=aspect_epoch()&&kernel_data.integrator.num_lights==2&&
      kernel_data.integrator.use_light_tree&&INTEGRATOR_STATE(state,path,bounce)==0&&
      (INTEGRATOR_STATE(state,path,flag)&PATH_RAY_CAMERA);
  int mode=eligible?int(kernel_data_fetch(lights,0).max_bounces)-200:0;
  if((mode==1||mode==2||mode==5||mode==6||mode==19)&&positive_split(kg,state,sd,mode,-1,1.f,render_buffer,positive_gain))return;
#endif
'''+marker)
    a=s.index('    if (!light_sample_from_position(',a)
    b=s.index('\n  }',a)
    s=s[:a]+'''#ifdef __METALRT__
    if(mode==3||mode==4||(mode>=7&&mode<=10)||(mode>=14&&mode<=18)||mode==20||mode==21){
      int receiver=light_link_receiver_nee(kg,sd);
      int use=-1;
      float u=rand_light.z;
      if(mode>=7&&mode!=17){
        u=float(positive_key(state,0x94d049bbu)>>8)*(1.f/16777216.f);
        use=positive_choose(kg,state,sd,mode,receiver,u,render_buffer,&ls,positive_gain);
        if(use==0)return;
      }
      if(use<0&&!light_tree_sample<false>(kg,u,sd->P,sd->N,0.f,receiver,sd->flag,&ls))return;
      int lamp=~kernel_data_fetch(light_tree_emitters,ls.emitter_id).light.id;
      if((mode==3||mode==4||mode==17)&&uint(lamp)<2u&&ls.pdf_selection>0&&
         positive_split(kg,state,sd,mode,lamp,ls.pdf_selection,render_buffer,positive_gain))return;
      if(!light_sample<false>(kg,rand_light,sd->time,sd->P,sd->N,receiver,sd->flag,bounce,path_flag,&ls))return;
    }else
#endif
'''+s[a:]
    s=replace(s,'&ray, bsdf_eval_sum(&bsdf_eval), ls.group, mnee_vertex_count);',
                '&ray, positive_gain*bsdf_eval_sum(&bsdf_eval), ls.group, mnee_vertex_count);')
    m='  kernel_assert(ls.pdf != 0.0f);'
    s=replace(s,m,m+'''
#ifdef __METALRT__
    if(mode>=11&&mode<=13&&ls.type==LIGHT_POINT){
        const device KernelLight *l=&kernel_data_fetch(lights,ls.prim);
        float3 d=ls.P-l->co;
        float r=l->spot.radius;
        bool sphere=ls.u==42.f;
        float geo=sphere?fabs(length(d)-r):max(fabs(dot(d,normalize(l->co-sd->P))),length(d)-r);
        float norm=ls.eval_fac*(4.f*M_PI_F*M_PI_F*r*r);
        bool err=geo>1.e-4f*r||fabs(norm-1.f)>1.e-5f||(!sphere&&ls.u!=43.f);
        positive_count(kg,state,render_buffer,float3(sphere,!sphere,err));
        return;
    }
#endif''')
    p.write_text(s)
    p=k/'film/light_passes.h'
    s=p.read_text()
    i=s.index('ccl_device_inline void film_write_combined_pass(')
    j=s.index('{',i)+1
    p.write_text(s[:j]+'''
#ifdef __METALRT__
    if(kernel_data.integrator.num_lights==2){
        int m=int(kernel_data_fetch(lights,0).max_bounces)-200;
        if((m>=11&&m<=13)||(m>=16&&m<=19))return;
    }
#endif
'''+s[j:])
    p=k/'light/point.h'
    s=p.read_text()
    s=replace(s,'    /* Spherical light geometry. */','    if(klight->max_bounces>=211&&klight->max_bounces<=213)ls->u=42.f;\n    /* Spherical light geometry. */')
    s=replace(s,'    /* Point light with ad-hoc radius based on oriented disk. */','    if(klight->max_bounces>=211&&klight->max_bounces<=213)ls->u=43.f;\n    /* Point light with ad-hoc radius based on oriented disk. */')
    p.write_text(s.replace('  /* Texture coordinates. */','  if(klight->max_bounces>=211&&klight->max_bounces<=213)return true;\n  /* Texture coordinates. */',1))

def verify(kind,row,cache):
    import hashlib
    text=(cache/'PSO_GENERIC.metal').read_text()
    marks=['#define __METALRT__']
    if kind not in ('forward','guardcheck'):marks+=['ASPECT_COMPACT_COPY','int cap=min(num_states,1048576)']
    if kind in modes:marks+=['aspect_residual_base','positive_split','positive_choose']
    else:
        marks+=['aspect_terminal_miss']
        if kind not in ('forward','guardcheck'):marks+=['lens_sample','aspect_lens_fraction']
    if ('aspect_terminal_miss(' in text)!=(kind not in modes) or ('lens_sample(' in text)!=(kind in terminal.names):
        raise ValueError('stale positive overlay')
    if kind=='guardcheck':marks+=['point_light_intersect(&kernel_data_fetch(lights,1),&queued']
    for mark in marks:
        if mark not in text:raise ValueError('positive source drift '+mark)
    row['specialized']=hashlib.sha256(text.encode()).hexdigest()
