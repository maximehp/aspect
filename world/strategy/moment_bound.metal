// Conditional coefficient envelope on a fixed visible subset of one
// spherical source. All quantities are nonnegative on the admitted
// exterior hemisphere. Floating-point evaluation has no interval rounding.
inline float2 capRange(float u,float c,float s){
    float v=s*sqrt(max(0.f,1-u*u));
    return float2(u<=-c?-1:u*c-v,u>=c?1:u*c+v);
}
inline bool coefficientBound(SourceCap a,float r,float relative){
    if(a.inside||a.aa<=0||a.aa>1||dot(a.N,a.d)<=r||
       sign(dot(a.plane,a.V))*dot(a.plane,a.d)<=r*length(a.plane)||
       any(a.diffuse<0)||any(a.f0<0)||any(a.f0>1))return false;
    float c=1-a.cap,s=sqrt(a.cap*(2-a.cap));
    float2 nl=capRange(dot(a.N,a.k),c,s);
    float2 t=1+capRange(dot(a.V,a.k),c,s);
    if(nl.x<=1e-5f||t.x<=1e-5f)return false;
    float2 nh=saturate((dot(a.N,a.V)+nl)*rsqrt(2*t.yx));
    float2 den=nh*nh*(a.aa-1)+1;
    float2 D=a.aa/max(den*den,1e-12f);
    float2 G=.5f/max(nl*a.gv+a.nv*sqrt(nl*nl*(1-a.aa)+a.aa),1e-7f);
    float2 h=1-saturate(sqrt(.5f*t));
    float2 h5=h*h*h*h*h;
    float3 low=a.f0+(1-a.f0)*h5.y,high=a.f0+(1-a.f0)*h5.x;
    float3 lower=(1-high)*a.diffuse+D.x*G.y*low;
    float3 upper=(1-low)*a.diffuse+D.y*G.x*high;
    return all(upper-lower<=relative*lower);
}
inline float3 boundedResponse(instance_acceleration_structure scene,SourceCap a,
                               thread const DomainMask &m){
    float3 moment=0;
    #pragma clang loop unroll(disable)
    for(uint j=0;j<EMITTER_COUNT;j++){
        float3 t=emitterRule[j],w;
        float3 seg=sourceSegment(a,t.x,sqrt(t.x)*(t.y*a.X+t.z*a.Y),w);
        if(sampleSupport(0,m,seg)==3||!bandClear(scene,a.origin,seg))continue;
        moment+=w;
    }
    float projected=dot(a.N,moment);
    if(projected<=0)return 0;
    float3 w=normalize(moment);
    return sourceBRDF(a,w)*(projected/(float(EMITTER_COUNT)*dot(a.N,w)));
}
