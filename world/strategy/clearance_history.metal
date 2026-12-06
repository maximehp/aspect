// Diagnostic only. One tap per tile and lamp. Keep the previous actual
// launch, quadrature frame and geometric certificate. No color reuse.
struct ClearPast {
    ClearCert c;
    float4 o,k,x,y,n,d;
    uint4 bits;
};
inline bool clearUnaffected(device const uint *atlas,float3 a,float3 v){
    device const float4 *b=reinterpret_cast<device const float4*>(atlas);
    uint i=atlas[3],end=atlas[7];
    float pad=4e-6f*(1+length(a)+length(v));
    while(i<end){
        float4 l=b[2*i],h=b[2*i+1];
        if(!domainBox(l.xyz-a-pad,h.xyz-a+pad,v,v)){i=as_type<uint>(l.w);continue;}
        if(as_type<uint>(h.w)&&b[atlas[5]+i].w>0)return false;
        ++i;
    }
    return true;
}
// Local reprojection
inline void clearHistory(instance_acceleration_structure scene,SourceCap a,BeamReader g,uint light,ClearCert c){
    if(!g.tap||light>=2||!g.domainId)return;

    uint state=g.atlas[4];
    device ClearPast *bank=reinterpret_cast<device ClearPast*>(g.store+3*64*8192);
    device ClearPast *previous=bank+((1-(state&1))*2+light)*32400;
    device ClearPast &r=previous[g.domainId-1];
    device ClearPast &out=bank[((state&1)*2+light)*32400+g.domainId-1];
    if(state>1)clearProject(scene,a,g,previous,state);
    float motion=as_type<float>(g.atlas[6]);
    if(state>1&&r.bits.w==0x51eff00du&&r.bits.z+1==state){
        ClearCert old=r.c;
        SourceCap b=a;
        b.origin=r.o.xyz;b.k=r.k.xyz;b.X=r.x.xyz;b.Y=r.y.xyz;b.N=r.n.xyz;b.d=r.d.xyz;
        b.cap=r.k.w;b.dist=r.x.w;b.r2=r.y.w;b.d2=r.n.w;
        for(uint j=0;j<64;j++){
            float3 rule=emitterRule[j],w;
            float3 v=sourceSegment(b,rule.x,sqrt(rule.x)*(rule.y*b.X+rule.z*b.Y),w);
            bool previous=(r.bits[j>>5]>>(j&31))&1;
            bool actual=bandClear(scene,b.origin,v);
            clearBin(a,42+2*uint(previous)+uint(actual));
            bool stale=clearJoint(g.atlas,old,b.origin,v);
            if(stale){
                clearBin(a,46,actual,!actual);
                if(clearAccept(old,b.origin,b.origin+v,motion))clearBin(a,47,actual,!actual);
                if(clearLocal(g.atlas,b.origin,v))clearBin(a,61,actual,!actual);
                if(clearUnaffected(g.atlas,b.origin,v))clearBin(a,48,actual,!actual);
            }
            float3 next=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
            bool now=bandClear(scene,a.origin,next);
            clearBin(a,49+2*uint(previous)+uint(now));
            if(clearJoint(g.atlas,old,a.origin,next)){
                clearBin(a,53,now,!now);
                if(clearAccept(old,a.origin,a.origin+next,motion))clearBin(a,54,now,!now);
                if(clearLocal(g.atlas,a.origin,next))clearBin(a,62,now,!now);
                if(clearUnaffected(g.atlas,a.origin,next))clearBin(a,55,now,!now);
            }
            if(now&&!previous&&!clearAccept(old,a.origin,a.origin+next,motion))clearBin(a,56);
        }
    }
    out.c=c;out.o=float4(a.origin,0);out.k=float4(a.k,a.cap);out.x=float4(a.X,a.dist);
    out.y=float4(a.Y,a.r2);out.n=float4(a.N,a.d2);out.d=float4(a.d,0);
    uint2 bits=0;
    for(uint j=0;j<64;j++){
        float3 rule=emitterRule[j],w;
        float3 v=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
        if(bandClear(scene,a.origin,v))bits[j>>5]|=1u<<(j&31);
    }
    out.bits=uint4(bits,state,0x51eff00du);
}
