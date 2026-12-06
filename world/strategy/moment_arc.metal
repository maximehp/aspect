// Integrate open angular intervals of a binary mask. The split between
// open and uncertain support reproduces the empirical 36 band. No exact
// finite-precision certificate follows. The radial rule remains discrete.
inline bool arcEligible(SourceCap a,float radius,uint shape){
    return shape==2&&!a.inside&&dot(a.N,a.d)>radius&&a.nv>.04f&&
        sign(dot(a.plane,a.V))*dot(a.plane,a.d)>radius*length(a.plane)&&
        a.cap<.11f*a.aa*max(.06f,1+dot(a.k,a.V));
}
struct ArcAxis {float2 v;float span,mid,h,k;};
inline ArcAxis arcAxis(SourceCap a,float3 e){
    float2 b=float2(dot(e,a.X),dot(e,a.Y));
    float r=length(b);
    ArcAxis x={r>0?b/r:float2(0),r,atan2(-b.y,-b.x)*(.5f*invPi),
               dot(e,.0003f*a.N),dot(e,a.k)};
    return x;
}
template<bool Fast,bool Verify,int Limit>
inline float3 integrateArc(instance_acceleration_structure scene,SourceCap a,
                            thread const DomainMask &m,uint count){
    ArcAxis axis[Limit];
    if(Fast)for(uint i=0;i<m.size;i++)axis[i]=arcAxis(a,m.edge[i]);
    float4 moment=0;
    float3 correction=0;
    #pragma clang loop unroll(disable)
    for(uint j=0;j<count;j++){
        float q=(j+.5f)/float(count)*a.cap;
        float z=1-q,s=sqrt(q*(2-q));
        float t=a.dist*z-sqrt(max(0.f,a.r2-a.d2*q*(2-q)));
        float eps=2e-6f*(t+.0003f);
        float cut[4*Limit+1];uint flip[4*Limit];float2 tip[4*Limit+1];
        uint n=0,bits=0;
        for(uint i=0;i<m.size;i++){
            float3 e=m.edge[i];
            ArcAxis x=Fast?axis[i]:arcAxis(a,e);
            float h=Fast?x.h-t*z*x.k:dot(e,.0003f*a.N-t*z*a.k);
            float span=t*s*x.span;
            for(uint k=0;k<2;k++){
                uint bit=1u<<(i+4*k);
                float height=h+(k?eps:-eps);
                if(height<=-span){bits|=bit;continue;}
                if(height>=span)continue;
                float c=clamp(height/span,-1.f,1.f);
                float halfWidth=acos(-c)*(.5f*invPi);
                float begin=fract(x.mid-halfWidth),end=begin+2*halfWidth;
                if(end<1)bits|=bit;
                float2 lateral=sqrt(max(0.f,1-c*c))*float2(-x.v.y,x.v.x);
                for(uint b=0;b<2;b++){
                    float v=b?fract(end):begin;
                    uint l=n++;
                    while(l>0&&cut[l-1]>v){
                        cut[l]=cut[l-1];flip[l]=flip[l-1];
                        if(Fast)tip[l]=tip[l-1];
                        --l;
                    }
                    cut[l]=v;flip[l]=bit;
                    if(Fast)tip[l]=c*x.v+(b?-lateral:lateral);
                }
            }
        }
        cut[n]=1;tip[n]=float2(1,0);
        uint opened=0,unknown=0;
        float start=0,mass=0,rayMass=0;
        float2 first=float2(1,0),xy=0;
        for(uint i=0;i<=n;i++){
            float len=cut[i]-start;
            if((bits&15)!=(bits>>4)){unknown|=1u<<i;rayMass+=len;}
            else if(((m.truth>>(bits&15))&1)==0&&len>0){
                opened|=1u<<i;mass+=len;
                if(Fast){
                    float2 delta=tip[i]-first;
                    xy+=float2(delta.y,-delta.x);
                }else{
                    float l=start*(2*M_PI_F),h=cut[i]*(2*M_PI_F);
                    xy+=float2(sin(h)-sin(l),cos(l)-cos(h));
                }
            }
            if(Fast)first=tip[i];
            start=cut[i];
            if(i<n)bits^=flip[i];
        }
        float u=fract((j+.5f)*.61803398875f);
        if(rayMass>0){
            float3 test;
            bandDraw(a,z,s,fract(u+.41421356f),cut,n,unknown,rayMass,test);
            if(bandClear(scene,a.origin,t*test-.0003f*a.N))
                correction+=rayMass*sourceBRDF(a,test);
        }
        if(mass<=0)continue;
        if(Verify){
            float3 w;
            bandDraw(a,z,s,u,cut,n,opened,mass,w);
            float3 seg=t*w-.0003f*a.N;
            if(sampleSupport(2,m,seg)!=2){
                if(bandClear(scene,a.origin,seg))correction+=mass*sourceBRDF(a,w);
                continue;
            }
        }
        moment+=float4((s*.5f*invPi)*xy,z*mass,mass);
    }
    return (momentValue(a,moment)+correction)/float(count);
}
template<bool Fast,bool Verify>
inline float3 arcResponse(instance_acceleration_structure scene,SourceCap a,
                           thread const DomainMask &m,uint count){
    // Most admitted laws need no more than two planes. Specialization
    // halves the worst event-array footprint there.
    if(Fast&&m.size<=2)return integrateArc<Fast,Verify,2>(scene,a,m,count);
    return integrateArc<Fast,Verify,4>(scene,a,m,count);
}
