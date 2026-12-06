// First angular moment of a circular cap intersected by a hemisphere.
// Integrals use d omega / pi. Supply float3, dot, sqrt, fabs and atan2.
// See RADIANCE.md for units, assumptions, accuracy and residual weighting.
#ifndef ASPECT_LENS_H
#define ASPECT_LENS_H

#ifdef ASPECT_LENS_POLYNOMIAL
// y > 0. Fold atan2 to |u| <= tan(pi/8) before the odd series.
inline float aspect_upper_angle(float y,float x) {
    float ax=fabs(x);
    float r=y>ax?ax/y:y/ax;
    int fold=r>0.414213562373095f;
    float u=fold?(r-1.f)/(r+1.f):r, s=u*u;
    float a=u*(1.f+s*(-1.f/3.f+s*(1.f/5.f+s*(-1.f/7.f+
            s*(1.f/9.f+s*(-1.f/11.f+s*(1.f/13.f-s/15.f)))))));
    if(fold)a+=0.7853981633974483f;
    if(y>ax)a=1.5707963267948966f-a;
    return x<0.f?3.141592653589793f-a:a;
}
#else
inline float aspect_upper_angle(float y,float x) {return atan2(y,x);}
#endif

// F(a) = a - sin(a) cos(a). Avoid cancellation near a vanishing arc.
inline float aspect_arc(float y,float x) {
    float a=aspect_upper_angle(y,x);
    if(a<.25f) {
        float s=a*a;
        return a*s*(2.f/3.f+s*(-2.f/15.f+s*(4.f/315.f-s*2.f/2835.f)));
    }
    return a-y*x/(x*x+y*y);
}

// Keep n.omega >= 0 within z.omega >= sqrt(1-t).
// z,n are unit vectors. t=sin^2(half angle) in [0,1].
// g^2 >= t includes tangency, coincident hemispheres and zero measure.
inline float3 aspect_lens(float t,float3 z,float3 n) {
    float g=dot(z,n);
    float k=t-g*g;
    if(!(k>0.f))return (g<0.f?0.f:t)*z;
    float a=sqrt(k),c=sqrt(1.f-t);
    float beta=aspect_arc(a,-g*c),gamma=aspect_arc(a,c);
    return (1.f/3.141592653589793f)*(t*beta*z+gamma*n);
}

// Fraction of cap solid angle retained, for 0 < t <= 1. Gauss-Bonnet
// gives twice [atan2(a,-g) - c atan2(a,-gc)]. Difference the angles
// before division by the small cap height. Clamp only roundoff here.
inline float aspect_lens_fraction(float t,float g) {
    float k=t-g*g;
    if(!(k>0.f))return g<0.f?0.f:1.f;
    float a=sqrt(k),c=sqrt(1.f-t),h=t/(1.f+c);
    float delta=g==0.f?0.f:aspect_upper_angle(a*fabs(g)*h,k+g*g*c);
    float f=(aspect_upper_angle(a,-g*c)+(g<0.f?-delta:delta)/h)
            *(1.f/3.141592653589793f);
    return f<0.f?0.f:f>1.f?1.f:f;
}
#endif
