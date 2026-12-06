// Equal solid angle. The annulus i contains 4*(2*i+1) sectors.
inline float3 spRing(uint j){
    float i=floor(sqrt(j*.25f)),m=4*(2*i+1);
    return float3(4*i*i/EMITTER_COUNT,4*(i+1)*(i+1)/EMITTER_COUNT,M_PI_F/m);
}
// Bound phi jointly over direction and receiver changes. Both angle
// terms are monotone in x and r/d. Add azimuth rotation about the frame.
inline float spRingError(uint j,float f,float v0,float v1){
    float3 u=spRing(j);
    float2 low=spAngles(u.x,v0),high=spAngles(u.y,v1);
    float lo=max(0.f,low.x-high.y),hi=min(.5f*M_PI_F,high.x-low.y);
    return max(f-lo,hi-f)+2*sin(hi)*sin(.5f*u.z);
}
// Continuous sector averages of 1,u,v,x,u²-v²,2uv,xu,xv,x²u,x²v.
// x=u²+v². All sectors have the same weight in the World denominator.
inline void spRingMom(uint j,thread float4 &m,thread float4 &n,thread float4 &r){
    float3 b=spRing(j),t=emitterRule[j];
    float2 h=t.yz*(sin(b.z)/b.z);
    float p=sqrt(b.x),q=sqrt(b.y),d=1/(b.y-b.x);
    m=float4(1,h*((q*b.y-p*b.x)*d/1.5f),t.x);
    n=float4(float2(t.y*t.y-t.z*t.z,2*t.y*t.z)*(t.x*sin(2*b.z)/(2*b.z)),0,0);
    r=float4(h*((q*b.y*b.y-p*b.x*b.x)*d/2.5f),
             h*((q*b.y*b.y*b.y-p*b.x*b.x*b.x)*d/3.5f));
}
