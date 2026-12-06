// Analytic angular moments and a signed residual split. Experimental.
// See RADIANCE.md. Supply float3 arithmetic, dot and sqrt before inclusion.
// Integrals use d omega / pi. Unit axis, 0 <= sin^2(half angle) <= 1.
// A miss or a history value alone conveys no clearance.
#ifndef ASPECT_RADIANCE_H
#define ASPECT_RADIANCE_H
typedef struct {
    float area, first, transverse, axial;
} AspectCap;

inline AspectCap aspect_cap(float sin2) {
    float h=sin2/(1.f+sqrt(1.f-sin2));
    AspectCap c;
    c.area=2.f*h;
    c.first=sin2;
    c.transverse=h*h*(1.f-h*(1.f/3.f));
    c.axial=c.area-2.f*c.transverse;
    return c;
}

// Coefficients of 1, n.w and (n.w)(m.w), including host-supplied units.
// The last term integrates a product of two linear directional factors.
// Signed throughout. Hemisphere clipping, visibility and MIS remain caller work.
inline float3 aspect_cap_integrate(AspectCap c,float3 axis,float3 n,float3 m,
                                   float3 a,float3 b,float3 d) {
    float x=dot(n,axis);
    float q=c.transverse*dot(n,m)+(c.axial-c.transverse)*x*dot(m,axis);
    return c.area*a+(c.first*x)*b+q*d;
}

// Common specialization for cosine response with constant radiance.
// Exact for a complete cap above the receiving horizon and Lambertian albedo.
inline float3 aspect_cap_cosine(float sin2,float axis_cos,float3 radiance_albedo) {
    return (sin2*axis_cos)*radiance_albedo;
}

// Deliver the base immediately. Add gain times the COMPLETE conventional
// contribution, including zeros, only on survival. inv_p >= 1, with a fresh
// Bernoulli(1/inv_p) independent conditional on the base and ordinary result.
inline float3 aspect_residual_base(float3 integral,float gain) {
    return (1.f-gain)*integral;
}
#endif
