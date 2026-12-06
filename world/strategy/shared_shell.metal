// A sphere endpoint with outward unit normal q and every point on
// its segment must be above the same tangent support plane, provided
// BOTH endpoints pass the reader guard. A box meets the plane only if
// q.c + abs(q).a >= h. Each octant fixes the signs. Its four spherical
// triangles share the existing 18 vertex tests. Round outward as in
// walkPositive. For back endpoints / uncertain reconstruction the
// reader queries hardware unless another independent blocker suffices.
inline uint shellOutside(float3 c,float3 a,float h){
    if(h>length(abs(c)+a))return ~0u;
    float3 v=-c;
    h=min(h,.70f*h);
    uint result=~0u;
    // Vertex masks
    return result;
}
