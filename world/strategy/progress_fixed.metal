// Only one positive conjunction from a current convex face is converted.
// Keep prior heterogeneous masks separate. This never treats an exposed
// side as clear. Padding anticipates ordinary angular boundary fallback.
inline uint2 contactBits(BeamReader g,SourceCap a,float r,uint raw,thread uint &last){
    device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);
    device const float4 *p=b+2*as_type<uint>(b[1].w);
    uint links=as_type<uint>(p[0].x),i=raw-1;
    uint key=as_type<uint>(p[links+i/4][i%4]);
    if(!key||key==last)return 0;
    last=key;
    uint group=as_type<uint>(p[key+1].w);
    float3 x=a.origin-p[group].xyz,D=a.d-.0003f*a.N;
    float d=a.dist,c=1-a.cap,pad=8e-6f*(1+length(x)+length(a.origin)+d);
    if(!(d-r>8*pad&&c>.05f&&a.cap>1e-10f))return 0;
    DomainMask q={};
    uint shape=domainFace(p+key,x,D,r,pad,q);
    if(shape==3)return uint2(~0u);
    if(shape!=1||!q.size)return 0;
    float4 inv=1/float4((d-r)*c,d,sqrt(a.cap*(2-a.cap)),sqrt(2*a.cap)/c);
    device const uint2 *table=reinterpret_cast<device const uint2*>(p+as_type<uint>(p[0].y));
    uint2 mask=uint2(~0u);
    for(uint j=0;j<q.size&&any(mask!=0u);j++)mask&=diskMask(table,a,inv,q.edge[j],pad);
    return mask;
}
