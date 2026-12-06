#ifdef __METAL_VERSION__
typedef float4 V;
#else
typedef simd_float4 V;
#endif
struct Camera {V eye,f,r,u;};
struct Face {V ax,box,mat; int base,w,h,pad,moving;};
struct Node {V lo,hi;};
struct Params {
    Camera cam;
    V ball,F,water;
    int count,lights,nodes,mirror;
    int sites,taps,bounce,lon;
    V panel[32]; int ids[512],movers,mobileLights,keep,fill,audit;
    int family,key;float plane;int pad;V strips[16];
};
