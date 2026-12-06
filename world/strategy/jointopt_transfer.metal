// A deliberately approximate alternative. Carry a positive field across
// nearby origins, remodulate the local material, then move the estimated
// obstruction through the common depth before pricing the local correction.
// Keep unpooled local contributions. No cleared support follows from pooling.
inline float3 jointPool(SourceCap a,JointObs o){
    float3 value=o.sum/EMITTER_COUNT;
    float3 b=sourceBRDF(a,a.k),norm=b+.08f*(a.diffuse+a.f0)+1e-5f;
    float3 average=norm*simd_sum(value)/max(simd_sum(norm),float3(1e-6f));
    float count=simd_sum(1.f),r=sqrt(a.r2);
    float3 x=-a.d+.0003f*a.N,mean=simd_sum(x)/count,dx=x-mean;
    float3 n=simd_sum(a.N)/count;
    float radius2=simd_sum(dot(dx,dx))/count;
    bool similar=count>=4&&dot(a.N,n)>.975f&&
        max(dot(dx,dx),radius2)<.000225f*a.d2&&dot(a.N,a.d)>r&&
        sign(dot(a.plane,a.V))*dot(a.plane,a.d)>r*length(a.plane)&&!a.inside;
    float shrink=float(JO_SHRINK)*float(similar);
#if JO_MOVE
    float neg=simd_sum(o.hits),pos=simd_sum(o.valid)-neg;
    float t=clamp(simd_sum(o.depth)/max(neg,1.f),.005f,.995f);
    float3 dark=simd_sum((1-t)*o.hits*dx+t*r*(a.X*o.dark.x+a.Y*o.dark.y))/max(neg,1.f);
    float3 open=simd_sum((1-t)*(o.valid-o.hits)*dx+t*r*(a.X*o.open.x+a.Y*o.open.y))/max(pos,1.f);
    float3 h=open-dark;
    h-=mean*(dot(h,mean)/max(1e-8f,dot(mean,mean)));
    float scale=length(h);h/=max(scale,1e-8f);
    if(neg>0&&pos>0&&scale>1e-7f&&shrink>0){
        float x0=-dot(h,.5f*(open+dark))/(t*r);
        float x1=x0+(1-t)*dot(h,dx)/(t*r);
        float shift=jointArea(x1)-jointArea(x0);
        float p=pos/(pos+neg);
        average=max(float3(0),average+b*clamp(shift,-p,1-p));
    }
#endif
    return mix(value,average,shrink);
}
