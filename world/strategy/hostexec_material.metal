// Private lowering of the explicitly validated single opaque Principled
// expression. The closure formulas below are pulled from this host at build.
inline void hx_material(KernelGlobals kg,thread ShaderData *sd,int tag,float3 tex){
    float3 N=safe_normalize_fallback(sd->N,sd->N);
    float3 valid_reflection_N=maybe_ensure_valid_specular_reflection(sd,N);
    float3 base_color=max(tex*object_color(kg,sd->object),zero_float3());
    float3 clamped_base_color=min(base_color,one_float3());
    float roughness=saturatef(object_alpha(kg,sd->object));
    float metallic=float(tag&1);
    float alpha_x=sqr(roughness),alpha_y=alpha_x;
    float3 T=zero_float3();
    const float specular_ior_level=.5f,ior=1.5f,thinfilm_thickness=1.e-5f;
    const float thinfilm_ior=1.33f,subsurface_weight=0.f;
    const Spectrum specular_tint=one_spectrum();
    const bool reflective_caustics=true;
    const ClosureType distribution=CLOSURE_BSDF_MICROFACET_MULTI_GGX_GLASS_ID;
    Spectrum weight=one_spectrum();
    // COMPILED LAYERS
}
