kernel void EXEC_NAME(constant Frame &a [[buffer(0)]],device const uint *atlas [[buffer(1)]],
 instance_acceleration_structure scene [[buffer(2)]],device atomic_uint *history [[buffer(3)]],
 device const Vertex *vertices [[buffer(4)]],device const uint *indices [[buffer(5)]],
 device const uint *starts [[buffer(6)]],device const HitBatch *batches [[buffer(7)]],
 device const ExecPoint *points [[buffer(8)]],device uint *visible [[buffer(9)]],
 texture2d<uint,access::read> owner [[texture(0)]],texture2d<float,access::write> dst [[texture(1)]],
 uint2 xy [[thread_position_in_grid]]){
    if(!owner.read(xy).x)return;
    BeamReader g={atlas,vertices,indices,starts,batches};
    uint id=xy.x+3840*xy.y;
    g.domainId=1+xy.x/16+240*(xy.y/16);
    g.positiveKey=id;g.history=history;g.primaryClear=true;
    g.quadrant=((xy.x>>3)&1u)|((xy.y>>2)&2u);
    EXEC_PHASE
    ExecPoint v=points[id];
    float3 direct=0;
    for(uint i=0;i<uint(a.lightCount);++i)
        direct+=sphereResponse(scene,g,a.features.w>0,i,a.light[i].xyz,a.lampOptions[i].w,a.power[i].xyz,
            v.p,v.n,v.v,v.plane,v.diffuse,v.f0,v.aa);
    float3 L=float3(v.base)+direct;
    float3 tone=opticalDisplay(L);
    EXEC_WRITE
}
