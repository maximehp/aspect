// Spiral rank is radial order. On the near spherical surface axial
// endpoint depth increases from d-r to (d²-r²)/d. Bound it over
// contiguous words instead of borrowing a far-rim depth for the centre.
inline float invDepth(SourceCap a,float u){
    float q=u*a.cap,z=1-q;
    float t=a.dist*z-sqrt(max(0.f,a.r2-a.d2*q*(2-q)));
    return 1/(t*z);
}
inline void depthCut(thread LiveSet &b,DiskBank bank,SourceCap a,float3 n,float h){
    float H=h+.0003f*dot(n,a.N),nz=dot(n,a.k);
    float2 u=float2(dot(n,a.X),dot(n,a.Y));
    float len=length(u);
    if(len<1e-8f){intersectDisk(b,bank,a,n,h);return;}
    float s=1/(abs(u.x)+abs(u.y));float2 w=u*s;
    uint m=uint(clamp(floor(abs(w.x)*16+.5f),0.f,16.f));
    float2 p=copysign(float2(float(m),float(16-m))/16,w);
    uint side=uint(w.x<0)+2*uint(w.y<0);
    uint row=(side*17+m)*64;
    float error=length(w-p)+.00002f;
    for(uint j=0;j<SW;j++){
        float q=(H>0?float(32*j):min(float(EMITTER_COUNT),float(32*j+32)))/EMITTER_COUNT;
        float v=H*invDepth(a,q)-nz;
        v=max(v*bank.inv.z,v*bank.inv.w);
        int i=int(ceil((v*s+error)*32))+32;
        if(i>=64)b.w[j]=0;
        else if(i>=0)b.w[j]&=bank.p[(row+uint(i))*SW+j];
    }
}
