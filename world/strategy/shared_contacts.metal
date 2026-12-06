// Additional directions on actual imported launches. Test disagreements
// at the production trims. Separately ask whether changing those trims
// affects binary visibility. Count only sites surviving the old prefix.
inline bool trimClear(instance_acceleration_structure scene,SourceCap a,float3 v,float b){
    float len=length(v);
    if(len<=3*b)return true;
    intersector<triangle_data,instancing> z;
    z.assume_geometry_type(geometry_type::triangle);
    z.force_opacity(forced_opacity::opaque);
    z.accept_any_intersection(true);
    return z.intersect(ray(a.origin,v/len,b,len-2*b),scene,255).type==intersection_type::none;
}
inline void probeAngle(instance_acceleration_structure scene,SourceCap a,
                       thread const DomainMask &m,thread const DomainMask &prior,
                       uint shape,float3 D,float r,float u,float phi,uint type){
    float3 w,v=sourceSegment(a,u,sqrt(u)*(cos(phi)*a.X+sin(phi)*a.Y),w);
    if(sampleSupport(0,prior,v)==3)return;
    uint answer=walkSupport(shape,m,v,D,r);
    bool actual=bandClearRaw(scene,a.origin,v);
    bool sensitive=trimClear(scene,a,v,.0001f)!=actual||trimClear(scene,a,v,.0004f)!=actual;
    uint cls=answer==3?2:answer?1:0;
    tally(a,46+3*type+cls,answer&&actual!=(answer!=3),sensitive);
    tally(a,60+type,actual,sensitive);
}
inline void probes(instance_acceleration_structure scene,SourceCap a,
                   thread const DomainMask &m,thread const DomainMask &prior,
                   uint shape,float3 D,float r,uint seed){
    if(!m.saved||(seed&1023))return;
    for(uint j=0;j<16;j++)
        probeAngle(scene,a,m,prior,shape,D,r,1.f-0x1p-18f,(j+.5f)*(2*M_PI_F/16),0);
    for(uint j=0;j<4&&m.size;j++){
        float u=(j+.5f)*.25f,q=u*a.cap,z=1-q,s=sqrt(q*(2-q));
        float t=a.dist*z-sqrt(max(0.f,a.r2-a.d2*s*s));
        float angle[9];uint n=0;
        for(uint k=0;k<m.size;k++){
            float3 e=m.edge[k];
            float2 v=float2(dot(e,a.X),dot(e,a.Y));
            float h=dot(e,.0003f*a.N-t*z*a.k),span=t*s*length(v);
            if(!(span>abs(h)))continue;
            for(uint signId=0;signId<2;signId++){
                float phi=atan2(v.y,v.x)+(signId?-1.f:1.f)*acos(h/span);
                phi=fract(phi/(2*M_PI_F))*(2*M_PI_F);
                uint i=n++;
                while(i&&angle[i-1]>phi){angle[i]=angle[i-1];--i;}
                angle[i]=phi;
                probeAngle(scene,a,m,prior,shape,D,r,u,phi,1);
                for(int b=-1;b<=1;b+=2){
                    probeAngle(scene,a,m,prior,shape,D,r,u,phi+b*1e-6f,2);
                    probeAngle(scene,a,m,prior,shape,D,r,u,phi+b*5e-4f,2);
                }
            }
        }
        if(!n)continue;
        angle[n]=angle[0]+2*M_PI_F;
        for(uint i=0;i<n;i++){
            float gap=angle[i+1]-angle[i];
            if(gap>1e-7f&&gap<.003f)
                probeAngle(scene,a,m,prior,shape,D,r,u,angle[i]+.5f*gap,3);
        }
    }
}
