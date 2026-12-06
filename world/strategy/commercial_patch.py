"""Compile a reviewed host graph downstream of stock texture evaluation.

No host buffer fields are borrowed. The admission check in commercial.py
is mandatory. Only a private source copy can be used, and the unmodified
overlay remains the fallback for packets outside that contract.
"""
from pathlib import Path
from cycles_patch import replace
import cycles_terminal as old
import hostexec_patch as hx

here=Path(__file__).resolve().parent
def strip(s,start,end,body=''):
    a=s.index(start);b=s.index(end,a)
    return s[:a]+body+s[b:]

def specialize(s):
    # Only the admitted Principled closure can be constructed on a
    # nonempty surface. Keep the real stack, closure order, host Fresnel
    # and caustics handling. Mixed metallic and mapped roughness are live.
    i=s.index('    case CLOSURE_BSDF_PRINCIPLED_ID: {')
    prefix=s[:i]
    suffix=s[s.index('    default:\n      break;\n  }\n\n  return offset;',i):]
    body=s[i:s.index('    case CLOSURE_BSDF_DIFFUSE_ID: {',i)]
    body=strip(body,'      /* Before any actual shader components','      /* Metallic component')
    body=strip(body,'      /* Transmission component','      /* Apply IOR adjustment')
    body=strip(body,'      /* Diffuse/Subsurface component','      ccl_private OrenNayarBsdf *bsdf =')
    body=strip(body,'        const float diffuse_roughness =','        /* setup bsdf */','        const float diffuse_roughness=0.f;\n')
    body=strip(body,'      if (anisotropic >','\n#ifdef __CAUSTICS_TRICKS__')
    body=strip(body,'      const float specular_ior_level =','      const float roughness =','      const float specular_ior_level=.5f;\n')
    body=strip(body,'      const Spectrum specular_tint =','      const float ior =','      const Spectrum specular_tint=one_spectrum();\n')
    body=strip(body,'      float alpha = stack_valid(alpha_offset)','      const float thinfilm_thickness =')
    body=strip(body,'#ifdef __SUBSURFACE__\n      const float subsurface_weight','\n      const float specular_ior_level','      const float subsurface_weight=0.f;')
    return prefix+body+suffix

def early(k):
    # The direction comes from the real host sample, including its
    # exact random dimensions. Bound the offset before evaluating the
    # remaining lobes. This never changes the surviving PDF or weights.
    p=k/'integrator/surface_shader.h';s=p.read_text()
    key='ccl_device int surface_shader_bsdf_sample_closure(KernelGlobals kg,'
    src=(here/'hostexec.metal').read_text()
    src=src[src.index('inline bool hx_line('):src.index('// Pull the support')]
    s=replace(s,key,src+'\n'+key)
    key='  label = bsdf_sample(kg, sd, sc, path_flag, rand_bsdf, &eval, wo, pdf, sampled_roughness, eta);'
    p.write_text(replace(s,key,key+'''
  if((*pdf>0.f)&&(label&LABEL_REFLECT)&&hx_line(sd->P,sd->Ng,normalize(*wo),false,0.f)){
      *pdf=0.f;
      return LABEL_NONE;
  }
'''))

def install(base,k):
    if k=='stock':return
    if k=='fused':return hx.install(base,k)
    root=base/'source/kernel'
    old.terminal(root)
    if k=='forward':return
    if k in ('material','native'):
        p=root/'svm/closure.h'
        p.write_text(specialize(p.read_text()))
        hx.narrow(root)
    if k in ('late','native'):early(root)
    if k not in ('material','native','late'):raise ValueError(k)
