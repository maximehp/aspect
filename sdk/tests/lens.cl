#ifdef __cplusplus
#define kernel
#define global
#endif
kernel void contacts(global const float *data,global int *out) {
    unsigned i=get_global_id(0);
    float t=data[4*i];
    float3 n=V(data[4*i+1],data[4*i+2],data[4*i+3]),z=V(0,0,1);
    float3 b=aspect_lens(t,z,n),c=aspect_lens(t,z,-n);
    out[6*i]=int_bits(b.x);out[6*i+1]=int_bits(b.z);
    out[6*i+2]=int_bits(c.x);out[6*i+3]=int_bits(c.z);
    out[6*i+4]=int_bits(aspect_lens_fraction(t,n.z));
    out[6*i+5]=int_bits(aspect_lens_fraction(t,-n.z));
}
