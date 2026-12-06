#include <metal_raytracing>
using namespace metal::raytracing;

// Same finite parametric intervals and analytic sphere as the software arm.
// Each sheet owns two adjacent triangles. Snap sheet hits to their exact
// plane in walk(), making the positive minimum exclude the source sheet.
int hardwareHit(constant Params &s, primitive_acceleration_structure accel,
                float3 p,float3 d,int origin,thread float &t,bool anyHit){
    int win=-1;
    if(origin!=-2){
        float3 v=p-s.ball.xyz;
        float a=dot(d,d),b=dot(v,d),c=dot(v,v)-s.ball.w*s.ball.w;
        float det=b*b-a*c;
        if(det>=0){
            float x=(-b-sqrt(det))/a;
            if(x>1e-6f&&x<t){if(anyHit)return -2;t=x;win=-2;}
        }
    }
    ray query(p,d,1e-6f,t);
    intersector<triangle_data> search;
    search.assume_geometry_type(geometry_type::triangle);
    search.accept_any_intersection(anyHit);
    auto h=search.intersect(query,accel);
    if(h.type==intersection_type::triangle){
        t=h.distance;return int(h.primitive_id/2);
    }
    return win;
}
