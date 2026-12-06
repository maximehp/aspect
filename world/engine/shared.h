#define GRID 32
#define SIDE 4
#define MAX_LIGHTS 32
#define PER_LIGHT (6*SIDE*SIDE)
#define NEAR_Z 0.02f
struct Frame {
    int lightCount,roughSamples,traceReturn,shadowSize;
    float4 features;
    float4 eye,forward,right,up,light[MAX_LIGHTS],power[MAX_LIGHTS],ambient,tint,lo,extent;
    // Camera near, far, orthographic, display transform. Zero near retains
    // the original infinite perspective projection.
    float4 projection,background,zenith,horizon,groundHorizon,nadir,sky;
    float4 lampOptions[MAX_LIGHTS],cone[MAX_LIGHTS],fog,fogOptions,tone,grade;
};
struct Draw {
    float4 offset,base,mrc,emission,optics;
#if defined(PLACED) || !defined(__METAL_VERSION__)
    float4x4 placement;
    float3x3 normals;
    float4 mappingScale,mappingOffset,backlight;
#endif
};
struct Donor { float4 p,n,flux,rho; };
