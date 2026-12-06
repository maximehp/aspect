// Local rays use an orthonormal frame. A signed, oriented boundary strip
// is either an annular cap or a finite conical wall (cylinders included).
// The profile compiler has already subtracted hidden interior intervals.
struct TurnHit {float t;float3 n;float2 uv;};
inline device const float4 *turnData(device const Vertex *v,float code){
    return reinterpret_cast<device const float4*>(v)+uint(-2-code);
}
inline TurnHit turnRange(device const float4 *data,float3 origin,float3 dir,float nearT,float farT,uint start,uint end){
    float3 u=data[1].xyz,v=data[2].xyz,z=cross(u,v);
    float3 o=origin-data[0].xyz;
    // Move the origin near the object before forming discriminants.
    float shift=-dot(o,dir)/dot(dir,dir);
    o=fma(dir,shift,o);
    float3 p=float3(dot(o,u),dot(o,v),dot(o,z)),d=float3(dot(dir,u),dot(dir,v),dot(dir,z));
    float best=farT-shift,low=nearT-shift;
    float3 normal=0;
    for(uint j=start;j<end;++j){
        float4 b=data[j+3];
        if(b.y<0){
            // Scale into unit sphere coordinates. One quadratic for the
            // entire curved meridian, independent of any mesh tolerance.
            float3 inv=1/float3(-b.y,-b.y,b.z);
            float3 o=(p-float3(0,0,b.x))*inv,vlocal=d*inv;
            float a=dot(vlocal,vlocal),g=dot(o,vlocal),c=dot(o,o)-1;
            float disc=fma(-a,c,g*g);
            if(disc<0)continue;
            float root=-g-copysign(sqrt(disc),g);
            for(int i=0;i<2;i++){
                float t=i&&root!=0?c/root:root/a;
                if(t<low||t>=best)continue;
                float3 n=fma(vlocal,t,o)*inv;
                if(b.w>0&&n.z<0)continue;
                normal=normalize(u*n.x+v*n.y+z*n.z);best=t;
            }
            continue;
        }
        float dz=b.z-b.x,dr=b.w-b.y;
        if(dz==0){
            if(d.z==0)continue;
            float t=(b.x-p.z)/d.z;
            if(t<low||t>=best)continue;
            float2 q=fma(d.xy,t,p.xy);
            float r2=dot(q,q);
            if(r2>=min(b.y*b.y,b.w*b.w)&&r2<=max(b.y*b.y,b.w*b.w)){
                best=t;normal=-sign(dr)*z;
            }
            continue;
        }
        // Squaring radial distance introduces the opposite nappe. Restrict
        // to the original height interval where the linear radius is >= 0.
        float h=p.z-b.x;
        float ta=(b.x-p.z)/(d.z==0?1:d.z),tb=(b.z-p.z)/(d.z==0?1:d.z);
        if(d.z==0?(p.z<min(b.x,b.z)||p.z>max(b.x,b.z)):(min(ta,tb)>best||max(ta,tb)<low))continue;
        float k=dr/dz,r=fma(k,h,b.y),s=k*d.z;
        float a=dot(d.xy,d.xy)-s*s,g=dot(p.xy,d.xy)-r*s,c=dot(p.xy,p.xy)-r*r;
        float det=fma(-a,c,g*g);
        if(det<0)continue;
        float q=-g-copysign(sqrt(det),g);
        if(a==0&&g==0)continue;
        float t0=a==0?-c/(2*g):q/a,t1=(q==0||a==0)?t0:c/q;
        for(int i=0;i<2;i++){
            float t=i?t1:t0;
            if(t<low||t>=best||(d.z!=0&&(t<min(ta,tb)||t>max(ta,tb))))continue;
            float2 xy=fma(d.xy,t,p.xy);
            float2 radial=length_squared(xy)>0?normalize(xy):float2(1,0);
            best=t;normal=normalize(dz*(u*radial.x+v*radial.y)-dr*z);
        }
    }
    if(all(normal==0))return {};
    return {best+shift,normal,.5f+fma(d.xy,best,p.xy)*data[1].w};
}
inline TurnHit turnHit(device const float4 *data,float3 origin,float3 dir,float nearT,float farT){
    return turnRange(data,origin,dir,nearT,farT,0,uint(data[0].w));
}
