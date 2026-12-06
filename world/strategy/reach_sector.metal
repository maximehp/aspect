// Finite support only. Partition physical sphere endpoints, independent
// of launch. A sphere circumscribing each patch serves as a cheap outer
// domain for existing face, contour and receiver transformations.
inline uint sectorIndex(float3 v){
    uint octant=uint(v.x<0)+2*uint(v.y<0)+4*uint(v.z<0);
#if SECTORS==8
    return octant;
#else
    float3 a=abs(v);
    return 4*octant+(a.x>a.y+a.z?0:a.y>a.z+a.x?1:a.z>a.x+a.y?2:3);
#endif
}
inline float4 sectorCap(uint j){
#if SECTORS==8
    float3 c=1.f/3.f;
    uint octant=j;
#else
    uint corner=j&3,octant=j/4;
    // Each corner patch has axis vertex plus both adjacent normalized
    // pair sums. The middle patch joins all three normalized pair sums.
    // The closest point on their plane to the center is the cap center.
    float3 c=sqrt(2.f)/3.f;
    if(corner!=3){
        float k=sqrt(2.f)-1.f;
        c=float3(k);c[corner]=1;
        c/=dot(c,c);
    }
#endif
    c*=select(float3(1),float3(-1),(uint3(1,2,4)&octant)!=0);
    return float4(c,sqrt(1-dot(c,c))+1e-5f);
}
// Consumer follows
inline float3 sectorResult(instance_acceleration_structure scene,BeamReader g,
    SourceCap a,uint light,float3 D,float radius,thread const DomainMask &prefix){
    // This probe uses the original 64 directions. Group surviving sites
    // so each local law is read at most once per receiver and sector.
    uint2 bins[SECTORS];
    uint live=0;
    float3 sum=0;
    for(uint j=0;j<64;j++){
        float3 rule=emitterRule[j],w;
        float3 v=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
        if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0||length(v)<=.0006f||
           sampleSupport(0,prefix,v)==3){
            // Preserve the original very short segment convention.
            if(length(v)<=.0006f&&sampleSupport(0,prefix,v)!=3)sum+=sourceBRDF(a,w);
            continue;
        }
        uint k=sectorIndex(v-D);
        if(!(live&(1u<<k)))bins[k]=0;
        live|=1u<<k;
        bins[k][j>>5]|=1u<<(j&31);
    }
    // Receiver counters
    while(live){
        uint k=ctz(live);live&=live-1;
        float4 cap=radius*sectorCap(k);
        DomainMask m={};
        uint shape=domainRead(g,light,a.origin,D+cap.xyz,cap.w,m,k+1);
        // Sector counters
        for(uint halfId=0;halfId<2;halfId++){
            uint pending=bins[k][halfId];
            while(pending){
                uint j=32*halfId+ctz(pending);pending&=pending-1;
                float3 rule=emitterRule[j],w;
                float3 v=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
                // Check actual endpoint containment even if a nominal
                // sphere root or sector classification rounded off.
                float pad=2e-6f*(1+length(a.origin)+length(D));
                uint answer=length(v-D-cap.xyz)+pad<cap.w?sampleSupport(shape,m,v):0;
                // Query counters
                if(answer==3)continue;
                if(!answer&&!bandClear(scene,a.origin,v))continue;
                sum+=sourceBRDF(a,w);
            }
        }
    }
    // Final counters
    return sum/64.f;
}
