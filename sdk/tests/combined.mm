// Run from the SDK directory. No World files, game runtime or external assets.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <aspect/skin.h>
#include <cassert>
#include <cstring>
#ifdef NDEBUG
#error This check requires assertions.
#endif

using namespace aspect::skin;

int main() { @autoreleasepool {
    auto dev = MTLCreateSystemDefaultDevice();
    assert(dev && dev.supportsRaytracing);
    auto read = [](NSString *path) {
        auto s = [NSString stringWithContentsOfFile:path encoding:NSUTF8StringEncoding error:nullptr];
        assert(s);
        return s;
    };
    // On the plane z=4 solve (2u+v, 3v) = 4*(ray.x, ray.y).
    NSString *probe = @"kernel void probe(device float4 *out [[buffer(0)]]) {"
        "auto a=aspect::uv_footprint(float3(2,0,0),float3(1,3,0),float2(1,0),float2(0,1),"
        "4,float3(0,0,1),float3(.01,0,0),float3(0,.01,0)); out[0]=float4(a.dx,a.dy); }";
    auto src = [NSString stringWithFormat:@"%@\n%@\n%@", read(@"metal/skin.metal"),
                read(@"metal/masked.metal"), probe];
    NSError *error = nil;
    auto lib = [dev newLibraryWithSource:src options:nil error:&error];
    if (!lib) { NSLog(@"%@", error); return 1; }

    // Identity and a quarter turn about Z followed by translation.
    Matrix palette[] = {{1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1},
                        {0,1,0,0,-1,0,0,0, 0,0,1,0, 1,2,3,1}};
    constexpr int count = 35;
    Vertex rest[count]{};
    Influence weights[count]{};
    Support mesh[2];
    for (int i=0; i<count; ++i) {
        bool edge = i >= 33;
        float x = edge ? (i==33 ? .01f : 400.f) : i*.125f;
        rest[i] = {{x,1,float(i%5)}, {1,0,0}, {.2f,.3f}};
        auto &w = weights[i];
        if (edge) w.weight[0]=1;
        else if (i) { w.weight[0]=2; w.bone[7]=1; w.weight[7]=3; }
        assert(mesh[edge].add({x,1,rest[i].position[2]}, w));
    }
    Box bounds[2];
    for (int j=0; j<2; ++j)
        assert(mesh[j].bounds(2, [&](unsigned k){ return palette[k]; }, bounds[j]));

    auto queue = [dev newCommandQueue];
    auto command = [queue commandBuffer];
    auto enc = [command computeCommandEncoder];
    auto pipeline = [&](NSString *name) {
        NSError *err = nil;
        auto p = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:name] error:&err];
        if (!p) NSLog(@"%@", err);
        assert(p);
        [enc setComputePipelineState:p];
    };
    auto bind = [&](int slot, NSUInteger bytes, const void *initial=nullptr) {
        auto b = [dev newBufferWithLength:bytes options:MTLResourceStorageModeShared];
        assert(b);
        if (initial) memcpy(b.contents, initial, bytes);
        [enc setBuffer:b offset:0 atIndex:slot];
        return b;
    };
    pipeline(@"aspect_deform");
    bind(0, sizeof(rest), rest);
    bind(1, sizeof(weights), weights);
    bind(2, sizeof(palette), palette);
    auto dst = bind(3, sizeof(rest));
    [enc dispatchThreads:MTLSizeMake(count,1,1) threadsPerThreadgroup:MTLSizeMake(32,1,1)];
    pipeline(@"probe");
    auto gradients = bind(0, 4*sizeof(float));
    [enc dispatchThreads:MTLSizeMake(1,1,1) threadsPerThreadgroup:MTLSizeMake(1,1,1)];
    [enc endEncoding];
    [command commit];
    [command waitUntilCompleted];
    assert(command.status == MTLCommandBufferStatusCompleted);

    float expected[] = {.02f,0,-.04f/6,.04f/3};
    auto g = static_cast<const float *>(gradients.contents);
    for (int i=0; i<4; ++i) assert(std::abs(g[i]-expected[i]) < 1e-6);
    auto v = static_cast<const Vertex *>(dst.contents);
    for (int i=0; i<count; ++i) {
        Vertex want = rest[i];
        if (i && i<33) {
            float x = rest[i].position[0];
            want.position[0] = .4f*x;
            want.position[1] = .4f+.6f*(x+2);
            want.position[2] += 1.8f;
            want.normal[0] = 2/std::sqrt(13.f);
            want.normal[1] = 3/std::sqrt(13.f);
        }
        // The two identity endpoints expose cancellation in center/extent bounds.
        auto &b = bounds[i>=33];
        for (int j=0; j<3; ++j) {
            float x = v[i].position[j];
            assert(std::abs(x-want.position[j]) < 2e-6);
            assert(x >= b.lo[j] && x <= b.hi[j]);
            assert(std::abs(v[i].normal[j]-want.normal[j]) < 2e-6);
        }
        assert(v[i].uv[0]==want.uv[0] && v[i].uv[1]==want.uv[1]);
    }
    NSLog(@"GPU skin, bounds and footprint checks passed.");
} }
