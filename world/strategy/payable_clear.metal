// Input has the registered World fields from survivor_linear.
inline SourceCap openCap(device const float4 *b){
    SourceCap a={};
    a.d=b[4].xyz;a.r2=b[4].w;a.d2=dot(a.d,a.d);a.dist=sqrt(a.d2);a.k=a.d/a.dist;
    float t=a.r2/a.d2;a.cap=t/(1+sqrt(1-t));
    a.X=b[6].xyz;a.Y=b[7].xyz;a.nv=b[6].w;a.aa=b[7].w;
    a.N=b[8].xyz;a.gv=b[8].w;a.V=b[9].xyz;a.plane=b[10].xyz;a.diffuse=b[11].xyz;a.f0=b[12].xyz;
    return a;
}
inline float3 sumOpen(SourceCap a,device const float4 *r,uint n,uint lane,uint width){
    float3 v=0;
    #pragma clang loop unroll(disable)
    for(uint j=lane;j<n;j+=width){float4 x=r[j];v+=x.x*sourceBRDF(a,direction(a,x));}
    return v;
}
inline float4 evaluate(device const float4 *b,device const float4 *t,uint4 c,uint lane,uint width){
    SourceCap a=openCap(b);
    device const float4 *r=t+c.y;
    uint mode=c.x,n=c.z,seed=sourceHash(uint(b[1].w)+uint(b[0].w)*0x9e3779b9u);
    float3 value=0;bool use=false;
    if(mode==1||mode==2||mode==3||mode==7){
        Lobe p={};if(eligible(a))p=fit(a,mode==7);
        use=p.valid;
        if(use&&lane==0){
            if(mode==3)value=sumOpen(a,t,16,0,1);
            else{
                value=mode==1?linearTerms(p,r[0])+tensorTerm(p,r[1]):p.c+.5f*p.z;
                for(uint k=0;k<4;k++){
                    float4 v;
                    if(mode==1){
                        v=r[2+k*n/4+(sourceHash(seed+k*2654435761u)&(n/4-1))];
                        v.x=1;
                    }else{
                        float u=(k+float(sourceHash(seed+k)>>8)*0x1p-24f)*.25f;
                        float a0=float(sourceHash(seed+k+29)>>8)*(6.28318530718f*0x1p-24f);
                        v=float4(1,sqrt(u)*cos(a0),sqrt(u)*sin(a0),u);
                    }
                    value+=.25f*(sourceBRDF(a,direction(a,v))-lobe(p,v));
                }
            }
        }
    }
    if(!use)value=sumOpen(a,mode==4?t:mode==5?t+16:mode==6?t+80:r+2,(mode==4||mode==6)?16:mode==5?64:n,lane,width);
    return float4(value*b[2].xyz,use?1.f:0.f);
}
kernel void serialSum(device const float4 *b [[buffer(0)]],device const float4 *t [[buffer(1)]],
                      device float4 *out [[buffer(2)]],constant uint4 &c [[buffer(3)]],uint i [[thread_position_in_grid]]){
    out[i]=evaluate(b+13*i,t,c,0,1);
}
kernel void parallelSum(device const float4 *b [[buffer(0)]],device const float4 *t [[buffer(1)]],
                        device float4 *out [[buffer(2)]],constant uint4 &c [[buffer(3)]],uint i [[thread_position_in_grid]]){
    uint lane=i&31;float4 v=evaluate(b+13*(i/32),t,c,lane,32);
    float3 s=simd_sum(v.xyz);if(!lane)out[i/32]=float4(s,v.w);
}
