"""Private, pinned Cycles source transformations. Keep all upstream notices."""
from cycles_patch import here,replace,spatial
import cycles_terminal as terminal

# Separate build families allow a stripped ordinary specialization without
# material routing, and the same lowering with the contact state enabled.
flags=dict(carrier=0,late=1,cast=2,lane=6,radial=10,constant=16,packed=48,
           paired=50,combined=58,latehit=58+128,early=58+64,tile=58+64+256)
def between(s,start,end):
    i=s.index(start);j=s.index(end,i)
    return s[i:j]
def closure(k):
    # Pull only the active layer equations from the host itself. All other
    # graph constants are validated before binding. Keep allocation order.
    s=(k/'svm/closure.h').read_text()
    metal=between(s,'      /* Metallic component */','      /* Transmission component */')
    metal=replace(metal,'        weight *= (1.0f - metallic);','        return;')
    spec=between(s,'      /* Apply IOR adjustment */','      /* Diffuse/Subsurface component */')
    diffuse=between(s,'      ccl_private OrenNayarBsdf *bsdf =','\n      break;')
    i=diffuse.index('        const float diffuse_roughness =')
    j=diffuse.index('        /* setup bsdf */',i)
    diffuse=diffuse[:i]+'        const float diffuse_roughness=0.f;\n'+diffuse[j:]
    return replace((here/'hostexec_material.metal').read_text(),'    // COMPILED LAYERS',metal+spec+diffuse)
def materials(k):
    p=k/'svm/svm.h';s=p.read_text()
    key='template<uint node_feature_mask, ShaderType type, typename ConstIntegratorGenericState>'
    s=replace(s,key,'#ifdef __METALRT__\n'+closure(k)+'\n#endif\n'+key)
    key='  int offset = sd->shader & SHADER_MASK;'
    s=replace(s,key,key+'''
#ifdef __METALRT__
  int hx=0;
  if(type==SHADER_TYPE_SURFACE&&(path_flag&PATH_RAY_CAMERA)&&sd->object!=OBJECT_NONE&&
     sd->type==PRIMITIVE_TRIANGLE&&sd->num_closure_left>0){
      hx=int(object_pass_id(kg,sd->object));
      if(hx==1100||hx==1101){hx_material(kg,sd,hx,one_float3());return;}
  }
#endif''')
    key='      offset = svm_node_tex_image(kg, sd, stack, node, offset);'
    s=replace(s,key,key+'''
#ifdef __METALRT__
      if((hx==1200||hx==1201)&&sd->num_closure==0){
          uint co,out,alpha,flags;
          svm_unpack_node_uchar4(node.z,&co,&out,&alpha,&flags);
          if(stack_valid(out)){
              hx_material(kg,sd,hx,stack_load_float3(stack,out));return;
          }
      }
#endif''')
    p.write_text(s)
def narrow(k):
    # Whole-packet graph admission. Retain original GGX and diffuse
    # implementations and all shared numerical postprocessing.
    p=k/'closure/bsdf.h';s=p.read_text()
    for mark in ('int bsdf_sample(KernelGlobals','    bsdf_eval(KernelGlobals'):
        i=s.index('  switch (sc->type) {',s.index(mark))
        j=s.index('    default:',i)
        block=s[i:j]
        cases=''
        for name in ('DIFFUSE','MICROFACET_GGX_GLASS'):
            z=between(block,'    case CLOSURE_BSDF_'+name+'_ID:', '      break;')
            cases+=z.replace('MICROFACET_GGX_GLASS_ID','MICROFACET_GGX_ID')+'      break;\n'
        s=s[:i]+'  switch (sc->type) {\n'+cases+s[j:]
    p.write_text(s)
def preflight(k,contacts):
    p=k/'integrator/surface_shader.h';s=p.read_text()
    key='ccl_device int surface_shader_bsdf_sample_closure(KernelGlobals kg,'
    functions=(here/'hostexec.metal').read_text()
    if contacts:functions+='\n'+(here/'hostexec_contact.metal').read_text()
    s=replace(s,key,'#ifdef __METALRT__\n'+functions+'\n#endif\n'+key)
    m='  label = bsdf_sample(kg, sd, sc, path_flag, rand_bsdf, &eval, wo, pdf, sampled_roughness, eta);'
    s=replace(s,m,m+'''
#ifdef __METALRT__
  if((hx_options()&1u)&&(*pdf>0.f)&&(label&LABEL_REFLECT)&&
     hx_line(sd->P,sd->Ng,normalize(*wo),false,0.f)){
      *pdf=0.f;
  }
#endif''')
    p.write_text(s)
    p=k/'integrator/shade_surface.h';s=p.read_text()
    m='  const ccl_private ShaderClosure *sc = surface_shader_bsdf_bssrdf_pick(sd, &rand_bsdf);'
    p.write_text(replace(s,m,m+'''
#ifdef __METALRT__
  uint hxopt=hx_options();
  int proposal=(hxopt&2u)?hx_pre(sd,sc,rand_bsdf,hxopt):0;
  if(hx_accept(proposal!=0,hxopt))return LABEL_NONE;
#endif'''))
def contacts(k,audit):
    p=k/'integrator/intersect_shadow.h';s=p.read_text()
    i=s.index('#ifdef __METALRT__\ninline bool aspect_epoch()')
    j=s.index('ccl_device bool integrate_intersect_shadow_opaque(',i)
    epoch=s[i:j]
    s=s[:i]+s[j:]
    i=s.index('#define ASPECT_SPATIAL_RAW ')
    j=s.index('#else\n  const bool opaque_hit = scene_intersect_shadow',i)
    s=s[:i]+'''  uint opt=hx_options(),mask=visibility&opaque_mask;
  uint cap=aspect_epoch()?uint(INTEGRATOR_STATE_ARRAY(0,shadow_isect,0,prim)):0u;
  uint pixel=INTEGRATOR_STATE(state,shadow_path,render_pixel_index);
  bool proved=(opt&128u)&&mask==PATH_RAY_SHADOW_OPAQUE&&hx_contact(pixel,ray,cap,opt);
#if ASPECT_AUDIT
  if(opt&64u)proved=INTEGRATOR_STATE(state,shadow_path,throughput).x>0.f;
#endif
  bool opaque_hit=proved;
  if(!proved||ASPECT_AUDIT){
      int2 pair=int2(-1);
      opaque_hit=aspect_observe(kg,ray,mask,pair);
      if(!proved&&cap&&mask==PATH_RAY_SHADOW_OPAQUE&&uint(pair.x)<1024u&&uint(pair.y)<4194304u){
          uint index=hx_index(pixel,ray->D,ray->self.light_prim,cap,opt);
          device atomic_uint *slot=(device atomic_uint *)&INTEGRATOR_STATE_ARRAY_WRITE(index,shadow_isect,0,object);
          atomic_store_explicit(slot,(uint(pair.x)<<22)|uint(pair.y),memory_order_relaxed);
      }
  }
#if ASPECT_AUDIT
  INTEGRATOR_STATE_WRITE(state,shadow_path,throughput)=make_float3(1.f,float(proved),float(proved&&!opaque_hit));
  INTEGRATOR_STATE_WRITE(state,shadow_path,num_hits)=0;
  return false;
#endif
'''+s[j:]
    p.write_text(s)
    p=k/'integrator/shade_surface.h';s=p.read_text()
    s=replace(s,'CCL_NAMESPACE_BEGIN','CCL_NAMESPACE_BEGIN\n'+epoch)
    key='  const bool is_transmission = dot(ls.D, sd->N) < 0.0f;'
    s=replace(s,key,'''  bool early_block=false;
#ifdef __METALRT__
  if((hx_options()&64u)&&aspect_epoch()){
      Ray test;
      light_sample_to_surface_shadow_ray(kg,sd,&ls,&test);
      if(test.self.object!=OBJECT_NONE)test.P=integrate_surface_ray_offset(kg,sd,test.P,test.D);
      uint cap=uint(INTEGRATOR_STATE_ARRAY(0,shadow_isect,0,prim));
      early_block=hx_contact(INTEGRATOR_STATE(state,path,render_pixel_index),&test,cap,hx_options());
      if(early_block&&!ASPECT_AUDIT)return;
  }
#endif
'''+key)
    if audit:
        s=replace(s,'&ray, bsdf_eval_sum(&bsdf_eval), ls.group, mnee_vertex_count);','&ray, make_float3(float(early_block)), ls.group, mnee_vertex_count);')
    p.write_text(s)

# Three competing physical layouts. All retain actual host queues and
# endpoint arithmetic. Only the contact family borrows the reset words.
flags.update(trim=0,compact=48,small=58,harvest=58)
ordinary=set('carrier late cast lane radial constant packed paired combined'.split())
slim={'trim','compact','small'}
shared={'harvest','latehit','early','tile'}
def install(d,kind):
    if kind=='stock':return
    k=d/'source/kernel'
    if kind=='forward':return terminal.terminal(k)
    mode=kind.removeprefix('audit_')
    audit=mode!=kind
    if mode not in flags:raise ValueError(kind)
    if mode in shared or mode in curves:spatial(d,'spatialaudit' if audit else 'spatial')
    terminal.terminal(k)
    materials(k)
    preflight(k,mode in shared)
    if mode not in ordinary:narrow(k)
    if mode in shared:contacts(k,audit)
    if mode in curves:curves_patch(k,mode.startswith(("count","traffic")))
    if mode in proofs:
        counters(k)
        duplicate(k)
    if mode in ("fused","direct","countdirect") or mode in cell or mode in curves:fuse(k)
    if mode in cell:share(k,mode.startswith(("count","traffic")))
    if mode in ("direct","countdirect"):direct(k)
    if mode=="countdirect":uv_counts(k)
    if mode!="countdirect" and mode.startswith(("count","traffic")):reads(k)
    if audit:wave_counts(k)
    if mode in keys:authored_keys(k,d.parent/"sphere/scene.json")

# Counter builds always retain candidate paths. The routes share code to make
# the cost of gathering proof separate from the uninstrumented execution.
proofs=dict(proof=58,proofcast=50,prooflane=54,materials=58+256)
flags.update(proofs)
def blank_film(k):
    p=k/'film/light_passes.h';s=p.read_text()
    for name in ('film_write_combined_pass','film_write_combined_transparent_pass'):
        i=s.index('{',s.index('ccl_device_inline void '+name+'('))+1
        s=s[:i]+'\n  return;\n'+s[i:]
    p.write_text(s)

def counters(k):
    blank_film(k)
    p=k/'svm/svm.h';s=p.read_text()
    key='    float3 N=safe_normalize_fallback(sd->N,sd->N);'
    p.write_text(replace(s,key,'    sd->closure_transparent_extinction=make_float3(1.f,1.f,float(tag>=1200));\n'+key))
    p=k/'integrator/shade_surface.h';s=p.read_text()
    key='      surface_shader_eval<node_feature_mask>(kg, state, &sd, render_buffer, path_flag);'
    s=replace(s,key,'      sd.closure_transparent_extinction=zero_spectrum();\n'+key+'''
#ifdef __METALRT__
      if(hx_options()&256u){
        float3 c=sd.closure_transparent_extinction;
        c.x=1.f;
        device float *buf=film_pass_pixel_render_buffer(kg,state,render_buffer);
        film_write_pass_spectrum(buf+kernel_data.film.pass_combined,c);
      }
#endif''')
    key='integrate_surface_bsdf_bssrdf_bounce('
    s=replace(s,key+'\n',key+'\n    ccl_global float *render_buffer,\n')
    s=replace(s,key+'kg, state',key+'render_buffer, kg, state')
    s=replace(s,'  if(hx_accept(proposal!=0,hxopt))return LABEL_NONE;','''
  bool omit=hx_accept(proposal!=0,hxopt);
  device float *buf=film_pass_pixel_render_buffer(kg,state,render_buffer)+kernel_data.film.pass_combined;
  if(!(hxopt&256u))film_write_pass_spectrum(buf,float3(float(proposal==1&&omit),float(omit),0.f));''')
    key='    const float3 D = normalize(bsdf_wo);'
    i=s.index(key);j=s.index('#ifdef __RAY_DIFFERENTIALS__',i)
    p.write_text(s[:j]+'''
#ifdef __METALRT__
    if(omit&&!(hxopt&256u)){
        Ray queued;
        integrator_state_read_ray(state,&queued);
        float t0,t1;
        bool lost=point_light_intersect(&kernel_data_fetch(lights,0),&queued,&t0)||
                  point_light_intersect(&kernel_data_fetch(lights,1),&queued,&t1);
        if(lost)film_write_pass_spectrum(buf,float3(0.f,0.f,1.f));
    }
#endif
'''+s[j:])

def fuse(k):
    # Same angular albedo appears twice in the reference Principled
    # dielectric. Hold it through compensation and scale by the updated
    # weight. No transmittance here. Preserve host LUT coordinates.
    p=k/'closure/bsdf_microfacet.h';s=p.read_text()
    key='ccl_device void bsdf_microfacet_setup_fresnel_generalized_schlick('
    a=s.index(key);b=s.index('\n}',a)
    body=s[a:b].replace(key,'ccl_device Spectrum hx_albedo(')
    key='  bsdf->sample_weight *= average(bsdf_microfacet_estimate_albedo(kg, sd, bsdf, true, true));'
    body=replace(body,key,'''  const Spectrum held=bsdf_microfacet_estimate_albedo(kg,sd,bsdf,true,true);
  bsdf->sample_weight*=average(held);''')
    p.write_text(s[:a]+body+'\n  return held*bsdf->weight;\n}\n\n'+s[a:])
    p=k/'svm/svm.h';s=p.read_text()
    a=s.index('          bsdf_microfacet_setup_fresnel_generalized_schlick(')
    b=s.index('          weight = closure_layering_weight(',a)
    p.write_text(s[:a]+'          const Spectrum albedo=hx_albedo(kg,bsdf,sd,fresnel,is_multiggx);\n'+s[b:])
    # Compile out runtime selection of the continuation operation. Authored
    # graph dispatch remains by tag, with stock for unadmitted objects.
    p=k/'integrator/surface_shader.h';s=p.read_text()
    p.write_text(replace(s,'return uint(kernel_data_fetch(lights,0).max_bounces)-512u;','return 50u;'))
flags.update(fused=50)

flags.update(direct=50)
def direct(k):
    # Move the generic interpreter, including its float stack and nested
    # closure setup, behind a non-inlined branch. Match the short texture
    # prefix using host instructions, never inferred image indices.
    p=k/'svm/svm.h';s=p.read_text()
    key='template<uint node_feature_mask, ShaderType type, typename ConstIntegratorGenericState>'
    a=s.index(key);b=s.index('{',a)
    wrapper=s[a:b]+'''{
#ifdef __METALRT__
    if(type==SHADER_TYPE_SURFACE&&(path_flag&PATH_RAY_CAMERA)&&sd->object!=OBJECT_NONE&&
       sd->type==PRIMITIVE_TRIANGLE&&sd->num_closure_left>0){
        int tag=int(object_pass_id(kg,sd->object));
        if(tag==1100||tag==1101){hx_material(kg,sd,tag,one_float3());return;}
        if((tag==1200||tag==1201)&&hx_flat(kg,sd,tag))return;
    }
#endif
    hx_generic<node_feature_mask,type>(kg,state,sd,render_buffer,path_flag);
}
'''
    s=s[:a]+'#ifdef __METALRT__\n'+(here/'hostexec_uv.metal').read_text()+'\n#endif\n'+s[a:]
    s=replace(s,'ccl_device void svm_eval_nodes(','ccl_device __attribute__((noinline)) void hx_generic(')
    p.write_text(replace(s,'CCL_NAMESPACE_END',wrapper+'\nCCL_NAMESPACE_END'))

cell={'cellbase','cell','subset','countcell','countsubset'}
flags.update(cellbase=50,cell=114,subset=242,countcell=114,countsubset=242)
def share(k,counts):
    p=k/'util/lookup_table.h';s=p.read_text()
    key='  const float data0 = lookup_table_read(kg, x, offset + xsize * index, xsize);'
    s=replace(s,key,(here/'hostexec_cell.metal').read_text()+'\n'+key)
    p.write_text('#define HX_COUNTS '+str(int(counts))+'\n'+s)
    if counts:read_counts(k)
def read_counts(k):
    p=k/'device/metal/context_begin.h';s=p.read_text()
    key='    constant KernelParamsMetal &launch_params_metal;'
    p.write_text(replace(s,key,key+'\n    float3 hx_reads=float3(0.f);'))
    p=k/'integrator/shade_surface.h';s=p.read_text()
    key='      surface_shader_eval<node_feature_mask>(kg, state, &sd, render_buffer, path_flag);'
    p.write_text(replace(s,key,'      hx_reads=float3(0.f);\n'+key+'''
      device float *buf=film_pass_pixel_render_buffer(kg,state,render_buffer);
      film_write_pass_spectrum(buf+kernel_data.film.pass_combined,hx_reads);'''))
    blank_film(k)

curves={'idle','prepare','curve','countcurve'}
flags.update(idle=50,prepare=114,curve=242,countcurve=242)
def curves_patch(k,counts):
    # Spatial reserves slot zero's object and primitive arrays. Replace
    # contact publication entirely. Capacity and compaction stay identical.
    p=k/'device/gpu/kernel.h';s=p.read_text()
    p.write_text(replace(s,'      if(state<cap)INTEGRATOR_STATE_ARRAY_WRITE(state,shadow_isect,0,object)=-1;',
                         '      ccl_gpu_kernel_call(hx_prepare(state,cap));'))
    p=k/'integrator/intersect_shadow.h';s=p.read_text()
    i=s.index('#define ASPECT_SPATIAL_RAW ');j=s.index('#else\n  const bool opaque_hit = scene_intersect_shadow',i)
    p.write_text(s[:i]+'  const bool opaque_hit=scene_intersect_shadow(kg,ray,visibility & opaque_mask);\n'+s[j:])
    p=k/'util/lookup_table.h';s=p.read_text()
    key='ccl_device float lookup_table_read_2D('
    s=replace(s,key,'#ifdef __METALRT__\n'+(here/'hostexec_curve.metal').read_text()+'\n#endif\n'+key)
    key='  const float data0 = lookup_table_read(kg, x, offset + xsize * index, xsize);'
    s=replace(s,key,'''#ifdef __METALRT__
#if HX_COUNTS
  hx_reads.x+=1.f;
#endif
  if(kernel_data.integrator.num_lights==2&&aspect_epoch()&&
     (uint(kernel_data_fetch(lights,0).max_bounces)&192u)==192u&&
     INTEGRATOR_STATE_ARRAY(0,shadow_isect,0,prim)>=101*128&&x>=0.f&&x<=1.f){
      int base=128*min(int(x*100.f+.5f),100);
      int row=hx_row(x,offset,xsize,ysize);
      if(row>=0&&as_type<uint>(x)==as_type<uint>(hx_held(base+96))){
#if HX_COUNTS
          hx_reads.y+=1.f;
          if(xsize==16)hx_reads.z+=1.f;
#endif
          float a=hx_held(base+row+index);
          if(t==0.f)return a;
          return (1.f-t)*a+t*hx_held(base+row+nindex);
      }
  }
#endif
'''+key)
    p.write_text('#define HX_COUNTS '+str(int(counts))+'\n'+s)
    if counts:read_counts(k)

proofs['closurecheck']=flags['closurecheck']=58+128+256
def duplicate(k):
    p=k/'device/metal/context_begin.h';s=p.read_text()
    key='    constant KernelParamsMetal &launch_params_metal;'
    p.write_text(replace(s,key,key+'\n    bool hx_stock=false;'))
    p=k/'svm/svm.h';s=p.read_text()
    s=replace(s,'      hx=int(object_pass_id(kg,sd->object));','      hx=hx_stock?0:int(object_pass_id(kg,sd->object));')
    p.write_text(s)
    p=k/'integrator/shade_surface.h';s=p.read_text()
    s=replace(s,'CCL_NAMESPACE_BEGIN','CCL_NAMESPACE_BEGIN\n#ifdef __METALRT__\n'+(here/'hostexec_check.metal').read_text()+'\n#endif')
    key='      sd.closure_transparent_extinction=zero_spectrum();'
    s=replace(s,key,'      int hx_before=sd.flag;\n'+key)
    key='        c.x=1.f;'
    p.write_text(replace(s,key,key+'''
        if(hx_options()&128u){
            int n=sd.num_closure;
            int flags=sd.flag;
            HxOptical prev[2];
            for(int j=0;j<min(n,2);j++)prev[j]=hx_read(&sd.closure[j]);
            sd.flag=hx_before;
            hx_stock=true;
            surface_shader_eval<node_feature_mask>(kg,state,&sd,render_buffer,path_flag);
            hx_stock=false;
            bool exact=n<=2&&sd.num_closure==n&&sd.flag==flags,nearby=exact;
            if(exact)for(int j=0;j<n;j++){
                HxOptical v=hx_read(&sd.closure[j]);
                exact=exact&&hx_near(prev[j],v,0.f);
                nearby=nearby&&hx_near(prev[j],v,.000001f);
            }
            c=float3(1.f,float(!exact),float(!nearby));
        }
'''))

# Instrument source-level scalar reads and issuing SIMD groups in the
# already separate diagnostics. No counter appears in the charged kernels.
traffic={'trafficbase':306,'trafficcell':370,'trafficsubset':498,
         'trafficidle':306,'trafficcurve':498}
flags.update(traffic)
cell.update(['trafficbase','trafficcell','trafficsubset'])
curves.update(['trafficidle','trafficcurve'])
def reads(k):
    p=k/'device/metal/context_begin.h';s=p.read_text()
    key='    float3 hx_reads=float3(0.f);'
    p.write_text(replace(s,key,key+'\n    float3 hx_memory=float3(0.f);'))
    p=k/'util/lookup_table.h';s=p.read_text()
    for key in ('  const float data0 = kernel_data_fetch(lookup_table, index + offset);',
                '  const float data1 = kernel_data_fetch(lookup_table, nindex + offset);'):
        s=replace(s,key,'  hx_memory+=float3(1.f,0.f,float(simd_is_first()));\n'+key)
    if 'inline float hx_held(' in s:
        key='inline float hx_held(int i){'
        s=replace(s,key,key+'\n    hx_memory+=float3(0.f,1.f,float(simd_is_first()));')
    p.write_text(s)
    p=k/'integrator/shade_surface.h';s=p.read_text()
    s=replace(s,'      hx_reads=float3(0.f);','      hx_reads=hx_memory=float3(0.f);')
    p.write_text(replace(s,'pass_combined,hx_reads);','pass_combined,(uint(kernel_data_fetch(lights,0).max_bounces)&256u)?hx_memory:hx_reads);'))

def wave_counts(k):
    # Fixed samples <=32. A per-sample event contributes one unit in
    # each separate base-64 digit. Ordinary paths still issue all queries.
    p=k/'integrator/intersect_shadow.h';s=p.read_text()
    key='  bool opaque_hit=proved;'
    s=replace(s,key,'''  bool whole=simd_all(proved),any_lane=simd_any(proved);
  float3 groups=(opt&128u)&&simd_is_first()?float3(1.f,float(whole),float(any_lane)):float3(0.f);
'''+key)
    p.write_text(replace(s,'float(proved&&!opaque_hit));','float(proved&&!opaque_hit))+64.f*groups;'))
    p=k/'integrator/shade_surface.h';s=p.read_text()
    i=s.index('    integrate_surface_direct_light(KernelGlobals')
    j=s.index('const ccl_private RNGState *rng_state)',i)
    s=s[:j]+'ccl_global float *hx_output, '+s[j:]
    s=replace(s,'integrate_surface_direct_light<node_feature_mask>(kg, state, &sd, &rng_state);',
                'integrate_surface_direct_light<node_feature_mask>(kg, state, &sd, render_buffer, &rng_state);')
    key='      if(early_block&&!ASPECT_AUDIT)return;'
    p.write_text(replace(s,key,'''      bool whole=simd_all(early_block),any_lane=simd_any(early_block);
      float3 groups=simd_is_first()?float3(1.f,float(whole),float(any_lane)):float3(0.f);
      device float *buf=film_pass_pixel_render_buffer(kg,state,hx_output);
      film_write_pass_spectrum(buf+kernel_data.film.pass_combined,
                               64.f*groups+4096.f*float3(1.f,float(early_block),0.f));
'''+key))

flags['countdirect']=50
def uv_counts(k):
    p=k/'svm/svm.h';s=p.read_text()
    key='if((tag==1200||tag==1201)&&hx_flat(kg,sd,tag))return;'
    s=replace(s,key,'if((tag==1200||tag==1201)&&hx_flat(kg,sd,tag)){sd->closure_transparent_extinction.z=1.f;return;}')
    key='    float3 N=safe_normalize_fallback(sd->N,sd->N);'
    p.write_text(replace(s,key,'    sd->closure_transparent_extinction=float3(1.f,float(tag>=1200),0.f);\n'+key))
    p=k/'integrator/shade_surface.h';s=p.read_text()
    key='      surface_shader_eval<node_feature_mask>(kg, state, &sd, render_buffer, path_flag);'
    p.write_text(replace(s,key,'      sd.closure_transparent_extinction=zero_spectrum();\n'+key+'''
      device float *buf=film_pass_pixel_render_buffer(kg,state,render_buffer);
      film_write_pass_spectrum(buf+kernel_data.film.pass_combined,sd.closure_transparent_extinction);'''))
    blank_film(k)

# Follow-up only. Compile the exact input keys into the reset expression.
# Keep the previous dictionary unchanged, including its charged failure.
keys={'keyidle','keycurve','countkey','traffickey'}
flags.update(keyidle=50,keycurve=242,countkey=242,traffickey=498)
curves.update(keys)
traffic['traffickey']=498

def authored_keys(k,packet):
    import json,struct
    data=json.loads(packet.read_text())
    slots={}
    for draw in data['draws']:
        r=float(data['materials'][draw['material']]['roughness'])
        if not 0<=r<=1:continue
        bits,=struct.unpack('=I',struct.pack('=f',r))
        slot=int(100*r+.5)
        slots.setdefault(slot,set()).add(bits)
    # A slot is a proposal only. Producer reconstructs the host's
    # transformed key. Reader still checks its own exact float bits.
    cases=['float r; switch(i){']
    for i,values in sorted(slots.items()):
        if len(values)==1:cases.append(f'case {i}:r=as_type<float>({min(values)}u);break;')
    cases.append('''default:
        if(j==96)INTEGRATOR_STATE_ARRAY_WRITE(index,shadow_isect,0,object)=as_type<int>(-1.f);
        return;
    }''')
    p=k/'util/lookup_table.h'
    p.write_text(replace(p.read_text(),'float r=float(i)/100.f;','\n'.join(cases)))
