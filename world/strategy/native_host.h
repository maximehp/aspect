// Private test bridge. Positions are in packet world units.
#define NEAR_Z 0.02f
#define MAX_LIGHTS 2
struct Frame {
    float4 eye,forward,right,up,tint,light[2],lampOptions[2];
    int lightCount;
    unsigned history;
    float displacement;
    unsigned phase,changed,rootCount,rootNode[32];
};
struct Surface {float4 offset,base,finish,emission;};
