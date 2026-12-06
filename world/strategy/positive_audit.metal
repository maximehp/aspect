
inline float3 posDense(instance_acceleration_structure scene,SourceCap a,uint seed,PosDecision z,device atomic_uint *counter){
    float3 sum=0;
    for(uint j=0;j<2048;j++){
        float2 x=posUnit(posLattice(j,2048,seed));
        float3 v=sourceDisk(scene,a,dot(x,x),x.x*a.X+x.y*a.Y);sum+=v;
#ifdef POS_REMAIN
        if(z.h<1&&(z.h==-1||dot(z.axis,x)>=z.h)){
            atomic_fetch_add_explicit(counter+14,1u,memory_order_relaxed);
            if(any(v>0))atomic_fetch_add_explicit(counter+15,1u,memory_order_relaxed);
        }
#endif
    }
    return sum/2048;
}
inline float3 domainResponse(instance_acceleration_structure scene,ARC_READER g,SourceCap a,float radius,uint light){
    DomainMask m={};uint shape=a.inside?0:domainRead(g,light,a.origin,a.d-.0003f*a.N,radius,m);
#ifdef POS_REMAIN
    PosDecision z={};z.reason=1;
    if(!shape&&g.primaryClear)z=posRemaining(scene,g,a,radius,m,light,false);
#else
    PosDecision z=posChoose(scene,a,radius,shape,m);
#endif
    uint3 op=0;
    float3 old=posOld(op,scene,g,a,radius,light);
    uint group=z.route==8?0:z.route?z.route:z.reason==1?(shape==3?4:5):z.reason==8?15:4+z.reason;
    uint seed=posSeed(a)+light;
    if(g.posCount){
        device atomic_uint *p=g.posCount+16+(group*64+(sourceHash(seed)&63))*16;
        uint t[14]={1,op.x,op.y,op.z,z.cost.draws,z.cost.hardware,z.cost.materials,
            z.cost.positive,z.cost.negative,uint(shape==1),uint(shape==2),uint(z.minus),uint(any(z.value<0)),m.size};
        for(uint j=0;j<14;j++)if(t[j])atomic_fetch_add_explicit(p+j,t[j],memory_order_relaxed);
        if(z.route&&((sourceHash(seed+9876)&(shape==2?511u:2047u))==0)){
            uint i=atomic_fetch_add_explicit(g.posCount,1u,memory_order_relaxed);
            if(i<32768){
                device float4 *q=reinterpret_cast<device float4*>(g.posCount+16+16*64*16)+4*i;
                q[0]=float4(old,float(light));q[1]=float4(z.value,float(z.route));
                q[2]=float4(posDense(scene,a,seed+1111,z,p),0);
                q[3]=float4(posDense(scene,a,seed+2222,z,p),2*invPi/(a.d2*(2-a.cap)));
            }
        }
    }
    return z.route?z.value:old;
}
