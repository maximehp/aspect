// Reuse the interval witnesses of a segment/box miss. Every blend of
// two outward box supports remains a support. Equalize origin and source
// margins after scaling the permitted origin displacement by 1/K.
inline float clearBox(float3 lo,float3 hi,float3 a,float3 b,float pad,thread float4 &best){
    float3 c=(lo+hi)*.5f,w=(hi-lo)*.5f+pad;
    float3 d=b-a,s=select(float3(-1),float3(1),d>=0);
    float3 dist=(c-a)*s,t0=(dist-w)/max(abs(d),1e-30f),t1=(dist+w)/max(abs(d),1e-30f);
    uint nearI=t0.x>=max(t0.y,t0.z)?0:t0.y>=t0.z?1:2;
    uint farI=t1.x<=min(t1.y,t1.z)?0:t1.y<=t1.z?1:2;
    if(max(0.f,t0[nearI])<=min(1.f,t1[farI]))return 0;
    float score=0;
    float3 n0=0,n1=0;n0[nearI]=-s[nearI];n1[farI]=s[farI];
    float x0=dot(n0,a-c)-w[nearI],y0=dot(n0,b-c)-w[nearI];
    float x1=dot(n1,a-c)-w[farI],y1=dot(n1,b-c)-w[farI];
    float k0=16*x0-y0,k1=y1-16*x1;
    float3 n=k1*n0+k0*n1;
    if(k0>0&&k1>0)clearAxis(n,a,b,c,w,pad,best,score);
    if(min(16*x0,y0)>score)clearAxis(n0,a,b,c,w,pad,best,score);
    if(min(16*x1,y1)>score)clearAxis(n1,a,b,c,w,pad,best,score);
    return score;
}
