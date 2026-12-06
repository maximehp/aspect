#include <metal_stdlib>
using namespace metal;

struct AspectSkinVertex { packed_float3 p, n; packed_float2 uv; };
struct AspectInfluence { ushort bone[8]; float weight[8]; };
static_assert(sizeof(AspectSkinVertex) == 32 && sizeof(AspectInfluence) == 48);

// Dispatch exactly one thread per vertex. The host validates indices and
// weights and orders all later raster or acceleration structure reads.
kernel void aspect_deform(uint i [[thread_position_in_grid]],
    device const AspectSkinVertex *rest [[buffer(0)]],
    device const AspectInfluence *skin [[buffer(1)]],
    device const float4x4 *palette [[buffer(2)]],
    device AspectSkinVertex *current [[buffer(3)]]) {
    AspectSkinVertex v = rest[i];
    float3 p = 0, n = 0;
    float sum = 0;
    for (int k = 0; k < 8; ++k) {
        float a = skin[i].weight[k];
        if (a <= 0) continue;
        float4x4 m = palette[skin[i].bone[k]];
        p += a * (m * float4(v.p, 1)).xyz;
        n += a * (m * float4(v.n, 0)).xyz;
        sum += a;
    }
    if (sum > 0) v.p = p / sum;
    if (dot(n, n) > 1e-20f) v.n = normalize(n);
    current[i] = v;
}
