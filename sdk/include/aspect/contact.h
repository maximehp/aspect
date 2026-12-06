// Opaque contact, experimental. Include after defining float3, vector +/−,
// dot, cross, length and fabs. Works inside a Metal context, OpenCL C and C++.
// No-hit here means unknown. Always retain ordinary traversal for unknowns.
// See CONTACT.md for caller obligations, units and numerical limitations.
#ifndef ASPECT_CONTACT_H
#define ASPECT_CONTACT_H
typedef struct {float3 a, e, f, n;} AspectFace;
typedef struct {float3 u, v, n;float h, edgeGuard, planeGuard;} AspectCone;

inline AspectFace aspect_face(float3 a, float3 b, float3 c) {
    AspectFace q;
    q.a=a; q.e=b-a; q.f=c-a; q.n=cross(q.e,q.f);
    return q;
}

// Retain an angular aperture at an actual launch. The caller chooses a
// length margin in the common coordinate frame. Decline degeneracies.
inline AspectCone aspect_bind(AspectFace f, float3 origin, float margin) {
    AspectCone q;
    float3 x=origin-f.a;
    q.u=cross(x,f.f); q.v=cross(f.e,x); q.n=f.n; q.h=-dot(x,f.n);
    q.edgeGuard=margin*(length(x)+length(f.e)+length(f.f)+margin);
    q.planeGuard=margin*length(f.n);
    return q;
}

// d may be unnormalized. lo and hi are parameters in origin+t*d.
// Homogeneous oriented areas divided by dot(n,d) are barycentrics.
inline int aspect_blocks(AspectCone q, float3 d, float lo, float hi) {
    float sign=q.h<0?-1.f:1.f;
    float z=sign*dot(q.n,d), h=fabs(q.h), pad=q.edgeGuard*length(d);
    float u=sign*dot(q.u,d), v=sign*dot(q.v,d);
    return q.edgeGuard>0 && q.planeGuard>0 && lo>=0 && hi>lo &&
           u>pad && v>pad && z-u-v>pad &&
           h>lo*z+q.planeGuard && h+q.planeGuard<hi*z;
}
#endif
