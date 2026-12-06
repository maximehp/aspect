// Compile as C++ or OpenCL C after prepending the three Aspect headers.
// data = (half gap at screen, moving origin x, endpoint x, high t).
#ifdef __cplusplus
#define kernel
#define global
#endif
inline unsigned aspect_screen(AspectMask *m,float3 o,float x,float y) {
    float3 a[4]={V(x,-4,1.5f),V(y,-4,1.5f),V(y,4,1.5f),V(x,4,1.5f)};
    return aspect_subtract(m,a,4,o,V(0,0,3),1.1f,.0002f,.0004f,.00001f);
}
kernel void contacts(global const float *data,global int *out) {
    unsigned i=(unsigned)get_global_id(0);
    float w=data[4*i];
    float3 o=V(data[4*i+1],0,0),d=V(data[4*i+2],0,3);
    AspectMask m={0};
    unsigned l=aspect_screen(&m,o,-4,-w),r=aspect_screen(&m,o,w,4);
    out[8*i]=aspect_mask_test(&m,d,.000002f);
    out[8*i+1]=l+4*r;
    AspectFace f=aspect_face(V(-4,-4,1.5f),V(4,-4,1.5f),V(0,4,1.5f));
    out[8*i+2]=aspect_blocks(aspect_bind(f,o,.00001f),d,0,data[4*i+3]);
    if(aspect_shifted(f,o,d,0,data[4*i+3],.00001f)!=out[8*i+2])out[8*i+2]=-2;
    // Repeated edge. No directness or clear claim.
    aspect_screen(&m,o,w,4);
    out[8*i+3]=aspect_mask_test(&m,d,.000002f);
    // Two new edges exceed the remaining capacity. Prior result survives.
    out[8*i+4]=aspect_screen(&m,o,-.12f,.12f);
    out[8*i+5]=aspect_mask_test(&m,d,.000002f);
    AspectMask complete={0};
    aspect_screen(&complete,o,-4,.01f);
    out[8*i+6]=aspect_screen(&complete,o,-.01f,4);
    out[8*i+7]=aspect_mask_test(&complete,d,.000002f);
}
