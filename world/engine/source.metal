// All estimators integrate the same normalized measure. Outside the lamp,
// q=1-cos(theta) and azimuth are uniform. Inside, use a cosine hemisphere.
struct SourceCap {
    float3 d,N,V,plane,diffuse,f0,k,X,Y,origin;
    float d2,r2,dist,cap,nv,gv,aa;
    bool inside;
};
inline float3 sourceBRDF(SourceCap a,float3 w){
    float nl=saturate(dot(a.N,w));
    if(nl<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)return 0;
    float3 H=normalize(a.V+w);
    float nh=saturate(dot(a.N,H)),vh=saturate(dot(a.V,H));
    float den=nh*nh*(a.aa-1)+1,D=a.aa/max(den*den,1e-12f);
    float G=.5f/max(nl*a.gv+a.nv*sqrt(nl*nl*(1-a.aa)+a.aa),1e-7f);
    float3 F=a.f0+(1-a.f0)*pow(1-vh,5.f);
    return (a.inside?1.f:nl)*((1-F)*a.diffuse+D*G*F);
}
inline float3 sourceSegment(SourceCap a,float x,float3 lateral,thread float3 &w){
    float q=x*a.cap,sin2=a.inside?x:q*(2-q);
    w=(a.inside?sqrt(max(0.f,1-x)):1-q)*a.k+sqrt(a.inside?1.f:a.cap*(2-q))*lateral;
    float along=dot(a.d,w);
    float t=a.inside?along+sqrt(max(0.f,a.r2-a.d2+along*along)):
                       a.dist*(1-q)-sqrt(max(0.f,a.r2-a.d2*sin2));
    return t*w-.0003f*a.N;
}
inline float3 sourceDisk(instance_acceleration_structure scene,SourceCap a,float x,float3 lateral){
    float3 w;
    float3 seg=sourceSegment(a,x,lateral,w);
    if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)return 0;
    float len=length(seg);
    if(len>.0006f){
        intersector<triangle_data,instancing> anyHit;
        anyHit.assume_geometry_type(geometry_type::triangle);
        anyHit.force_opacity(forced_opacity::opaque);
        anyHit.accept_any_intersection(true);
        if(anyHit.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none)return 0;
    }
    return sourceBRDF(a,w);
}
inline float3 sourceSample(instance_acceleration_structure scene,BeamReader g,bool masked,SourceCap a,float2 uv){
    float phi=uv.y*(2*M_PI_F);
    return sourceDisk(scene,a,uv.x,sqrt(uv.x)*(cos(phi)*a.X+sin(phi)*a.Y));
}
#include "source_controls.metal"
#if SOURCE_METHOD >= 10
#include "source_partial.metal"
#endif
