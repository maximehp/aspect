// One conditional draw per nonempty stratum of four spiral indices.
// Preserve isolated bits. The pilot has already been paid at unit weight.
inline float3 sampleRemaining(instance_acceleration_structure scene,BeamReader g,SourceCap a,
                              uint light,thread const DomainMask &m,LiveSet live){
    float3 sum=0;
    uint key=sourceHash(g.sampleID+0x9e3779b9u*light);
    for(uint k=0;k<SW;k++){
        uint row=live.w[k];
        for(uint nib=0;nib<8;nib++){
            uint v=(row>>(4*nib))&15u;
            if(!v)continue;
            uint count=popcount(v);
            uint r=(sourceHash(key+8*k+nib)>>16)*count>>16;
            while(r){v&=v-1;--r;}
            uint j=32*k+4*nib+ctz(v);
            float3 rule=emitterRule[j],w;
            float3 s=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
            if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0||sampleSupport(0,m,s)==3)continue;
            if(bandClear(scene,a.origin,s))sum+=float(count)*sourceBRDF(a,w);
        }
    }
    return sum;
}
