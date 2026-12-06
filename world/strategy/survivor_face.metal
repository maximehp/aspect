// A hit ID names one welded convex support. Recompute all predicates
// at this launch and source. A failed conversion carries no information.
inline uint survivorFace(BeamReader g,SourceCap a,float r,uint raw,thread uint &last,
                          thread DomainMask &q,thread float &pad){
    device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);
    device const float4 *p=b+2*as_type<uint>(b[1].w);
    uint links=as_type<uint>(p[0].x),i=raw-1;
    if(!raw||!links)return 0;
    uint key=as_type<uint>(p[links+i/4][i%4]);
    if(!key||key==last)return 0;
    last=key;
    uint group=as_type<uint>(p[key+1].w);
    float3 x=a.origin-p[group].xyz,D=a.d-.0003f*a.N;
    float d=a.dist,c=1-a.cap;
    pad=8e-6f*(1+length(x)+length(a.origin)+d);
    if(!(d-r>8*pad&&c>.05f&&a.cap>1e-10f))return 0;
    uint state=domainFace(p+key,x,D,r,pad,q);
    return state==3?3:state==1&&q.size?1:0;
}
