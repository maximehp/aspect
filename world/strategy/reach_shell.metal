// All exterior endpoint vectors Q lie on the front cap of a sphere.
// For launch offset u in [-B,B], r^2 + (D-u).(Q-D) <= 0.
// Thus k.(Q-D) <= h, with k=D/|D| and h=(|B|r-r^2)/|D|.
// Return an OUTER ellipsoid-free oriented support. This preserves every
// reachable near endpoint, even when light and occluder intersect.
struct ReachShell {float3 k;float h,r,ring;};
inline ReachShell shellAt(float3 D,float3 B,float r,float pad){
    float d=length(D),w=length(B)+pad+.0003f;
    float h=d>w+r?min(r,r*(w-r)/d+pad):r;
    return {D/max(1e-20f,d),h,r,sqrt(max(0.f,r*r-h*h))};
}
inline float shellSupport(ReachShell f,float3 n){
    float z=dot(f.k,n),l=length(n);
    if(f.h>=f.r||z*f.r<=l*f.h)return f.r*l;
    return z*f.h+f.ring*length(cross(f.k,n));
}
inline bool shellNode(float3 lo,float3 hi,float3 B,float3 D,float r,float pad,ReachShell f){
    // Historical s/p omit launch displacement in this interior test.
    // The d variant reserves an additional .0003 for the shifted path.
    if(dot(f.k,D)>length(B)+r+pad && length(max(abs(hi-D),abs(lo-D)))<r-pad)return false;
    if(!domainBox(lo-B-pad,hi+B+pad,D-r+B,D+r-B))return false;
    float3 c=(lo+hi)*.5f;
    float3 n=c-D*clamp(dot(c,D)/max(1e-25f,dot(D,D)),0.f,1.f);
    float h=max(dot(abs(n),B),dot(n,D)+shellSupport(f,n));
    if(dot(n,c)-dot(abs(n),(hi-lo)*.5f)>h+pad*(1+length(n)))return false;
    return dot(f.k,c)-dot(abs(f.k),(hi-lo)*.5f)<=max(dot(abs(f.k),B),dot(f.k,D)+f.h)+pad;
}
// A segment meeting a convex face has all projected edge signs alike.
// Both signs are possible across the launch box. Exclude the entire face
// if two edge signs are provably opposed, including the launch-plane cut.
inline bool shellReject(device const float4 *p,float3 x,float3 D,float3 B,float r,float pad,ReachShell f){
    uint n=as_type<uint>(p->w);
    float3 a=p[0].xyz-x;
    bool pos=false,neg=false;
    for(uint i=0;i<n;i++){
        float3 b=p[i+1==n?0:i+1].xyz-x,e=b-a,w=cross(a,e);
        float z=dot(w,D);
        float err=dot(B,abs(cross(D-a,e)))+r*length(B)*length(e)+pad*(length(w)+(1+length(a)+length(b))*length(D));
        if(z+shellSupport(f,w)<-err)neg=true;
        if(z-shellSupport(f,-w)>err)pos=true;
        if(pos&&neg)return true;
        a=b;
    }
    return false;
}
