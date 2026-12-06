#ifndef ASPECT_MASKED_METAL
#define ASPECT_MASKED_METAL
#include <metal_stdlib>
#include <metal_raytracing>

namespace aspect {
using namespace metal;
using namespace metal::raytracing;

// Differentiate origin + t*w = p0 + b1*e + b2*f on the triangle plane.
// Common ray origin. Edge vectors and direction changes share a basis.
// Projecting along the ray removes dt and any component parallel to w.
struct UVFootprint { float2 dx, dy; };
inline UVFootprint uv_footprint(float3 e, float3 f, float2 uv1_minus_uv0, float2 uv2_minus_uv0,
                                float t, float3 w, float3 dx, float3 dy) {
    float3 r=cross(f,w), s=cross(w,e);
    float det=dot(e,r);
    float scale=abs(det)>1e-20f ? t/det : 0;
    return {(uv1_minus_uv0*dot(dx,r)+uv2_minus_uv0*dot(dx,s))*scale,
            (uv1_minus_uv0*dot(dy,r)+uv2_minus_uv0*dot(dy,s))*scale};
}

// Instanced triangles. Require positive tMin. Zero is the miss sentinel.
// The caller supplies a pure accept(instance, geometry, primitive, bary, t).
template<class Mask>
inline float masked_distance(instance_acceleration_structure scene, float3 origin, float3 w,
                             float tMin, float tMax, Mask mask, uint visibility=255u) {
    if(tMax<=tMin)return 0;
    intersector<triangle_data,instancing> first;
    first.assume_geometry_type(geometry_type::triangle);
    auto h=first.intersect(ray(origin,w,tMin,tMax),scene,visibility);
    if(h.type==intersection_type::none)return 0;
    if(mask.accept(h.instance_id,h.geometry_id,h.primitive_id,
                   h.triangle_barycentric_coord,h.distance))return h.distance;

    // Reopen the rejected depth, including equal-distance candidates.
    float lo=max(tMin,as_type<float>(as_type<uint>(h.distance)-1u));
    intersection_params params;
    params.assume_geometry_type(geometry_type::triangle);
    params.force_opacity(forced_opacity::non_opaque);
    intersection_query<triangle_data,instancing> q;
    q.reset(ray(origin,w,lo,tMax),scene,visibility,params);
    while(q.next()){
        if(mask.accept(q.get_candidate_instance_id(),q.get_candidate_geometry_id(),
                       q.get_candidate_primitive_id(),q.get_candidate_triangle_barycentric_coord(),
                       q.get_candidate_triangle_distance()))
            q.commit_triangle_intersection();
    }
    return q.get_committed_intersection_type()==intersection_type::none?0:q.get_committed_distance();
}
}
#endif
