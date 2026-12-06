// Paid head observations are also ordinary quadrature sites. Retain them.
// Keep exactly the same visibility queries, including all unresolved and
// all guarded prior contact checks. No law says the remaining sites are lit.
inline bool posSmooth(SourceCap a,float r){
    return !a.inside&&a.dist>r+.001f&&a.nv>.04f&&dot(a.N,a.d)>r&&
        sign(dot(a.plane,a.V))*dot(a.plane,a.d)>r*length(a.plane)&&
        a.cap<POS_WIDTH*a.aa*max(.06f,1+dot(a.k,a.V));
}
inline PosDecision posTail(instance_acceleration_structure scene,SourceCap a,
                            thread const DomainMask &m,float3 head){
    PosDecision z={};z.route=13;z.minus=true;
    // Both head sites paid, both known positive. A continuous cap law
    // replaces the positive sum. Integrate the whole, subtract only dark
    // sites at the original weights. Its deterministic error relative to
    // H equals the full clear-source discrepancy, independent of visibility.
    z.cost.draws=2;z.cost.hardware=2;z.cost.materials=9;
#ifdef POS_JET
    float3 sum=64*posJetClear(a);z.cost.materials=3;
#else
    float3 sum=64*posClear(a);
#endif
    uint2 open=0;
    #pragma clang loop unroll(disable)
    for(uint i=2;i<64;i++){
        float3 v=emitterRule[i],w;
        float3 seg=sourceSegment(a,v.x,sqrt(v.x)*(v.y*a.X+v.z*a.Y),w);++z.cost.draws;
        bool lit=false;
        if(!m.size||sampleSupport(0,m,seg)!=3){
            z.cost.hardware+=uint(length(seg)>.0006f);
            lit=bandClear(scene,a.origin,seg);
        }
        if(lit)open[i>>5]|=1u<<(i&31);
        else {sum-=sourceBRDF(a,w);++z.cost.materials;}
    }
    if(popcount(open.x)+popcount(open.y)<32||any(sum<0)){
        // Poor subtraction or too few positives. Reconstruct the exact
        // direct order of the original material sum without retraversal.
        z.route=12;z.minus=false;sum=head;
        for(uint i=2;i<64;i++)if(open[i>>5]&(1u<<(i&31))){
            float3 v=emitterRule[i],w;
            sourceSegment(a,v.x,sqrt(v.x)*(v.y*a.X+v.z*a.Y),w);++z.cost.draws;
            sum+=sourceBRDF(a,w);++z.cost.materials;
        }
    }
    z.value=sum/64;return z;
}
