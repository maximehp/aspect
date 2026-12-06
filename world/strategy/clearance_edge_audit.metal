// Diagnostic only. Replay all individual exclusions on up to four
// actually open directions, one closed control and a displaced launch.
// Keeping the production packet small does not require this replay.
inline void edgeAudit(instance_acceleration_structure scene,device const uint *atlas,
                      SourceCap a,uint light,thread const EdgeProof &tile){
    uint s=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^as_type<uint>(a.origin.z)^light);
    if(s&127)return;
    uint lit=0,found=0,wrong=0;bool dark=false;
    float3 opens[5];
    for(uint j=0;j<64;j++){
        float2 uv=sourceSite(j,64,sourceHash(s+254943u));
        float phi=uv.y*(2*M_PI_F);
        float3 w,v=sourceSegment(a,uv.x,sqrt(uv.x)*(cos(phi)*a.X+sin(phi)*a.Y),w);
        bool yes=edgeAccept(tile,edgeSegment(a.origin,v)),actual=bandClear(scene,a.origin,v);
        if(actual){if(lit<4)opens[lit]=v;++lit;}
        else if(!dark){opens[4]=v;dark=true;}
        found+=yes&&actual;wrong+=yes&&!actual;
    }
    clearBin(a,4,found,wrong);
    if(lit==0||lit>4)return;
    clearBin(a,5,lit,found);
    float3 nominal=clearPoint(a,0)-a.origin;
    for(uint phase=0;phase<3;phase++){
        // 0 first nominal, 1 ideal seed with full typed expressions,
        // 2 ideal seed with trimmed fixed planes only.
        EdgeSegment first=edgeSegment(a.origin,phase?opens[0]:nominal);
        uint base=6+19*phase;
        for(uint j=0;j<=lit+1;j++){
            float3 shift=j==lit+1?.0005f*a.X:float3(0);
            float3 o=a.origin+shift;
            float3 v=opens[j==lit+1?0:j==lit?4:j]-shift;
            EdgeSegment other=edgeSegment(o,v);
            bool actual=bandClear(scene,o,v);
            EdgeCheck t={};
            EdgeProof q=edgeWalk(atlas,first,4096,other,phase==2,t);
            bool done=q.a.w==1;
            if(!j)clearBin(a,base+(done?0:t.failed?1:2),t.visits,t.visits>512);
            uint offset=j==0?0:j<lit?1:j==lit?2:3;
            bool compact=edgeAccept(q,other),full=done&&t.full,rigid=done&&t.rigid;
            clearBin(a,base+3+offset,done,actual);
            if(full)clearBin(a,base+7+offset,t.visits<=512,!actual);
            if(compact)clearBin(a,base+11+offset,t.visits<=512,!actual);
            if(rigid)clearBin(a,base+15+offset,t.visits<=512,!actual);
            if(compact&&!full)clearBin(a,63);
        }
    }
}
