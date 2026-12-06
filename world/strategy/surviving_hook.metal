    if(!shape&&!a.inside&&(g.primaryClear||AP_SECONDARY)&&a.cap>1e-8f&&a.cap<.94f&&
       a.dist>radius+.001f&&a.aa>0&&a.aa<=1&&all(a.f0>=0)&&all(a.f0<=1)&&all(a.diffuse>=0)){
        ApertureRecord stats={};
        uint seed=apertureSeed(a,light);
        DomainMask mask=m;
        if(!g.primaryClear)mask=DomainMask{};
#if AP_AUDIT
        bool observed=g.apCounts!=nullptr;
        stats.verify=observed&&((sourceHash(seed+84411u)&4095u)==0);
#endif
        float3 result=apertureResidual(scene,g,a,radius,light,mask,seed,g.primaryClear,stats);
#if AP_AUDIT
        if(observed){
            uint h=(sourceHash(seed)&8191u)+(g.primaryClear?0:8192u);
            uint counts[15]={1,stats.rays,stats.hits,stats.shade,stats.learned,stats.declines,
                             stats.empty,stats.split,stats.probes,uint(4096*stats.mass),
                             uint(stats.thin),uint(stats.verify),stats.nolink,stats.depth,stats.side};
            for(uint j=0;j<15;j++)atomic_fetch_add_explicit(g.apCounts+16+15*h+j,counts[j],memory_order_relaxed);
        }
        if(stats.verify){
            uint index=atomic_fetch_add_explicit(g.apCounts,1u,memory_order_relaxed);
            if(index<16384){
                device float4 *out=reinterpret_cast<device float4*>(g.apCounts+16+15*16384)+18*index;
                out[0]=float4(float(seed),float(g.primaryClear),float(light),stats.mass);
                out[1]=float4(stats.ref[0],float(stats.lit));
                out[2]=float4(stats.ref[1],float(stats.excluded));
                out[3]=float4(stats.bound,float(stats.falseDead));
                out[4]=float4(stats.positive,stats.negative,float(stats.violations),float(stats.cv));
                out[5]=float4(stats.ring,float(stats.reference));
                out[6]=float4(a.d,radius);
                out[7]=float4(a.N,a.cap);
                out[16]=float4(a.origin,0);out[17]=float4(stats.bad,0);
                out[8]=float4(result,0);
                #pragma clang loop unroll(disable)
                for(uint i=1;i<8;i++){
                    ApertureRecord extra={};
                    uint salt=sourceHash(seed+0x7faab350u+i);
                    float3 r=apertureResidual(scene,g,a,radius,light,mask,salt,false,extra);
                    out[8+i]=float4(r,0);
                }
            }
        }
#endif
        return result;
    }
