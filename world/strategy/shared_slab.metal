// Bound a family of arbitrary polygons between parallel planes. Keep
// the actual projected thickness and the union of possible footprints.
// Approximate plane detection changes admission only. Clearance uses
// the enclosing interval over every vertex that joined this family.
struct WalkSlabs {float4 a[2],b[2];uint used;};
inline uint slabBits(float4 b){return uint(b.y)|(uint(b.z)<<16);}
inline bool slabJoin(thread WalkSlabs &s,device const float4 *p,float3 x,float3 B,
                     float pad,uint maybe){
    if(!maybe)return true;
    float3 N=cross(p[1].xyz-p[0].xyz,p[2].xyz-p[0].xyz);
    if(!(length_squared(N)>0))return false;
    N=normalize(N);
    if(abs(dot(N,p[0].xyz-x))>dot(abs(N),B)+.0002f+4*pad)return false;
    for(uint j=0;j<2;j++){
        bool fresh=j>=s.used;
        float3 n=fresh?N:s.a[j].xyz;
        if(abs(dot(n,N))<.9999f)continue;
        float lo=fresh?INFINITY:s.a[j].w,hi=fresh?-INFINITY:s.b[j].x;
        for(uint i=0;i<as_type<uint>(p->w);i++){
            float t=dot(n,p[i].xyz-x);
            float err=pad+2e-6f*(1+length(x)+length(p[i].xyz));
            lo=min(lo,t-err);hi=max(hi,t+err);
        }
        if(!fresh&&hi-lo>max(.00015f,8*pad))continue;
        uint mask=fresh?maybe:maybe|slabBits(s.b[j]);
        s.a[j]=float4(n,lo);s.b[j]=float4(hi,float(mask&65535u),float(mask>>16),0);
        s.used+=uint(fresh);
        return true;
    }
    return false;
}
inline uint slabRead(float4 a,float4 b,float3 relative,float3 D,float r,float pad){
    float start=dot(a.xyz,relative),end=start+dot(a.xyz,D);
    float tol=walkTol(D,r)+2*pad;
    uint maybe=slabBits(b);
    if(start<a.w-pad)return maybe&~walkPositive(a.w-end-tol,-r*a.xyz);
    if(start>b.x+pad)return maybe&~walkPositive(end-b.x-tol,r*a.xyz);
    return maybe;
}
