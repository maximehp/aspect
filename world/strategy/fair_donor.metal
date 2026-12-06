// A physical subdomain of returned light. Follow only paths reaching
// a real landing beyond the first intersection with a given lamp ball.
// Do not add this to any other integral over the same directions.
inline float3 actualSupply(instance_acceleration_structure scene,constant Frame &f,
    device const Vertex *v,device const uint *ix,device const uint *starts,device const HitBatch *b,
    SourceCap a,float3 w,float t){
    float3 seg=t*w-.0003f*a.N;float len=length(seg);
    Landing h=land(scene,a.origin,seg/len,v,ix,starts,b,f);
    if(!h.hit||length(h.p-a.origin)<len-.0004f||length_squared(h.facing)==0)return 0;
    float3 result=h.em,n=normalize(h.facing),o=h.p+.0003f*n;
    for(uint i=0;i<2;i++){
        float3 d=f.light[i].xyz-h.p;float r=f.lampOptions[i].w,d2=length_squared(d);
        if(d2<=r*r)continue;
        float dist=sqrt(d2),c=sqrt(max(0.f,1-r*r/d2)),cap=(r*r/d2)/(1+c);
        float3 k=d/dist,x=normalize(cross(abs(k.z)<.8f?float3(0,0,1):float3(0,1,0),k)),y=cross(k,x);
        float value=0;
        for(uint j=0;j<4;j++){
            float phi=(j+.5f)*(2*M_PI_F*.61803398875f),q=cap*(j+.5f)*.25f,s=sqrt(q*(2-q));
            float3 l=(1-q)*k+s*(x*cos(phi)+y*sin(phi));
            float nl=max(0.f,dot(h.n,l));
            float along=dist*(1-q)-sqrt(max(0.f,r*r-d2*s*s));
            if(nl>0&&dot(n,l)>0&&bandClear(scene,o,along*l-.0003f*n))value+=nl;
        }
        result+=h.rho*f.power[i].rgb*(.25f*value*2*invPi/(d2*(1+c)));
    }
    return result;
}
template<uint Count,uint Method>
inline float3 windowRule(instance_acceleration_structure scene,constant Frame &f,
    device const Vertex *v,device const uint *ix,device const uint *starts,device const HitBatch *b,
    SourceCap a,thread const DomainMask &m){
    uint lane=simd_prefix_exclusive_sum(1u);
    if(Method==3){
        bool bad=false;
        float3 vec=fairEdge<4,false>(a,m,lane,bad);
        vec=simd_sum(vec);
        if(!simd_any(bad)&&dot(a.N,vec)>1e-6f){
            float3 w=normalize(vec);
            float s2=length_squared(cross(a.k,w));
            float t=dot(a.d,w)-sqrt(max(0.f,a.r2-a.d2*s2));
            if(!lane)return sourceBRDF(a,w)*(dot(a.N,vec)/max(1e-8f,dot(a.N,w)))*
                actualSupply(scene,f,v,ix,starts,b,a,w,t);
            return 0;
        }
    }
    float3 sum=0;
    uint seed=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.z))^(Method==4?989713u:6031u));
    for(uint j=lane;j<Count;j+=32){
        float2 uv=sourceSite(j,Count,seed);
        float q=uv.x*a.cap,s=sqrt(q*(2-q)),z=1-q;
        float t=a.dist*z-sqrt(max(0.f,a.r2-a.d2*s*s));
        if(Method==0||Method==4){
            float phi=2*M_PI_F*uv.y;
            float3 w=z*a.k+s*(cos(phi)*a.X+sin(phi)*a.Y);
            sum+=sourceBRDF(a,w)*actualSupply(scene,f,v,ix,starts,b,a,w,t);
        }else{
            float3 w,test;
            float2 mass=splitArc(a,m,q,t,uv.y,w,test);
            if(mass.x>0)sum+=mass.x*sourceBRDF(a,w)*actualSupply(scene,f,v,ix,starts,b,a,w,t);
            if(mass.y>0)sum+=mass.y*sourceBRDF(a,test)*actualSupply(scene,f,v,ix,starts,b,a,test,t);
        }
    }
    return simd_sum(sum)/float(Count);
}
