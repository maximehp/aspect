// Reuse the previous negative geometry tests for all unchanged groups.
// Reopen affected groups through their current hierarchy, including
// entrants that never touched the old walk. Any failure goes to hardware.
inline bool clearLocal(device const uint *atlas,float3 a,float3 v){
    device const float4 *b=reinterpret_cast<device const float4*>(atlas);
    uint i=atlas[3],end=atlas[7],stop=end,resume=0,visits=0;
    device const float4 *p=b+2*end;
    float3 shift=0;
    while(true){
        if(i==stop){if(!resume)return true;i=resume;stop=end;resume=0;shift=0;continue;}
        if(++visits>512)return false;
        float4 l=b[2*i],h=b[2*i+1];
        uint next=as_type<uint>(l.w),ptr=as_type<uint>(h.w);
        float pad=2e-6f*(1+length(a)+length(v)+length(shift)+length(l.xyz)+length(h.xyz));
        if(!domainBox(l.xyz+shift-a-pad,h.xyz+shift-a+pad,v,v)){i=next;continue;}
        if(ptr&0x80000000u){
            if(!b[atlas[5]+i].w){i=next;continue;}
            float4 t=p[ptr&0x7fffffffu];
            shift=t.xyz;resume=next;i=as_type<uint>(t.w);stop=as_type<uint>(b[2*i].w);continue;
        }
        if(ptr&&!(ptr&0x40000000u)){
            float4 side=0;
            if(!clearPolygon(p+ptr,shift,a,a+v,pad,side))return false;
        }
        ++i;
    }
}
inline bool clearJoint(device const uint *atlas,thread const ClearCert &c,float3 a,float3 v){
    if(!clearAccept(c,a,a+v,0))return false;
    if(!c.info.y)return true;
    device const float4 *p=reinterpret_cast<device const float4*>(atlas)+2*atlas[7];
    float4 side=0;
    return clearPolygon(p+c.info.y,p[c.info.z].xyz,a,a+v,4e-6f*(1+length(a)+length(v)),side);
}
inline void clearProject(instance_acceleration_structure scene,SourceCap a,BeamReader g,
                          device const ClearPast *previous,uint state){
    device const float4 *view=reinterpret_cast<device const float4*>(g.atlas)+g.atlas[5]+g.atlas[7];
    float3 d=a.origin-view[0].xyz;
    float z=dot(d,view[3].xyz);
    if(!(abs(z)>1e-6f))return;
    float2 xy=float2(dot(d,view[1].xyz),-dot(d,view[2].xyz))/z;
    if(any(abs(xy)>1.1f))return;
    int2 tile=int2(floor((xy+1)*float2(120,67.5f)));
    for(uint j=0;j<64;j++){
        float3 rule=emitterRule[j],w;
        float3 v=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
        bool actual=bandClear(scene,a.origin,v);
        bool candidate=false,center=false,small=false;
        for(int k=-12;k<=12;k++){
            int2 t=tile+int2((k+12)%5-2,(k+12)/5-2);
            if(any(t<0)||any(t>=int2(240,135)))continue;
            device const ClearPast &r=previous[t.y*240+t.x];
            if(r.bits.w!=0x51eff00du||r.bits.z+1!=state)continue;
            ClearCert c=r.c;
            if(clearJoint(g.atlas,c,a.origin,v)){
                candidate=true;center|=!k;
                small|=clearAccept(c,a.origin,a.origin+v,as_type<float>(g.atlas[6]));
            }
        }
        clearBin(a,9,actual);
        if(!candidate)continue;
        clearBin(a,16,actual,!actual);
        if(small)clearBin(a,17,actual,!actual);
        if(clearUnaffected(g.atlas,a.origin,v))clearBin(a,18,actual,!actual);
        if(clearLocal(g.atlas,a.origin,v)){
            clearBin(a,19,actual,!actual);
            if(center)clearBin(a,28,actual,!actual);
        }
    }
}
