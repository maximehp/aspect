// Flat float4 input per item (sin² aperture, direction cosine, gain, scale).
// Four-channel output checks angular coefficients and the signed split.
#ifdef __cplusplus
#define kernel
#define global
#endif
kernel void contacts(global const float *data,global int *out) {
    unsigned i=get_global_id(0);
    float x=data[4*i], y=data[4*i+1], gain=data[4*i+2], scale=data[4*i+3];
    float3 z=V(0,0,1),n=V(.3f,0,y),m=V(-.7f,0,.4f);
    AspectCap c=aspect_cap(x);
    float3 b=aspect_cap_integrate(c,z,n,m,V(1,0,0),V(0,1,0),V(0,0,1));
    float3 a=aspect_residual_base(aspect_cap_cosine(x,y,V(scale,0,0)),gain);
    out[4*i]=int_bits(b.x);
    out[4*i+1]=int_bits(b.y);
    out[4*i+2]=int_bits(b.z);
    out[4*i+3]=int_bits(a.x);
}
