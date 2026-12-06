// A quadratic in equal-area disk coordinates. Seven nodes determine the
// even and odd terms. Test diagonal variation against a held-out pair.
// This is an empirical response screen only.
struct Lobe {float3 c,x,y,u,v,w;bool valid;};
inline float3 linearTerms(Lobe p,float4 m){return p.c*m.x+p.x*m.y+p.y*m.z+p.u*m.w;}
inline float3 tensorTerm(Lobe p,float4 m){return p.v*m.x+p.w*m.y;}
inline float3 spValue(SourceCap a,float2 uv){
    return sourceBRDF(a,direction(a,float4(1,uv,dot(uv,uv))));
}
inline Lobe fit(SourceCap a){
    Lobe p={};p.c=sourceBRDF(a,a.k);
    float3 A=spValue(a,float2(1,0)),B=spValue(a,float2(-1,0));
    float3 C=spValue(a,float2(0,1)),D=spValue(a,float2(0,-1));
    p.x=.5f*(A-B);p.y=.5f*(C-D);
    p.u=.25f*(A+B+C+D)-p.c;p.v=.25f*(A+B-C-D);
    float h=.70710678f;
    float3 E=spValue(a,float2(h)),F=spValue(a,float2(-h));
    p.w=.5f*(E+F)-p.c-p.u;
    float3 G=spValue(a,float2(h,-h)),H=spValue(a,float2(-h,h));
    float3 err=max(abs(.5f*(E-F)-h*(p.x+p.y)),abs(.5f*(G-H)-h*(p.x-p.y)));
    err=max(err,abs(.5f*(G+H)-(p.c+p.u-p.w)));
    p.valid=all(err<=SP_TOL*max(p.c,float3(1e-5f)));
    return p;
}
