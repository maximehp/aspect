// Compile a stand-alone compute client. No World files or offline Metal tools.
import Foundation
import Metal

let device = MTLCreateSystemDefaultDevice()!
precondition(device.supportsRaytracing)
let module = try String(contentsOfFile: CommandLine.arguments[1], encoding: .utf8)
let client = """
using namespace metal;
struct PerInstance {
    device const uint *enabled;
    bool accept(uint instance, uint geometry, uint primitive, float2 bary, float t) const {
        return enabled[instance] && bary.x + bary.y <= 0.75f;
    }
};
kernel void example(raytracing::instance_acceleration_structure scene [[buffer(0)]],
                    device const uint *enabled [[buffer(1)]],
                    device float4 *result [[buffer(2)]], uint i [[thread_position_in_grid]]) {
    float3 w=normalize(float3(float(i)*.001f,0,1));
    float t=aspect::masked_distance(scene,float3(0),w,.001f,20.f,PerInstance{enabled});
    // Independent differential example on a unit XY plane.
    float3 x=float3(1,0,0), y=float3(0,1,0);
    float step=.001f*w.z;
    auto uv=aspect::uv_footprint(x,y,x.xy,y.xy,t,w,step*x,step*y);
    result[i]=float4(t,uv.dx.x,uv.dy.y,1);
}
"""
let library = try device.makeLibrary(source: module + "\n" + client, options: nil)
_ = try device.makeComputePipelineState(function: library.makeFunction(name: "example")!)
print("Standalone masked visibility compute pipeline compiled.")
