"""Motion protection diagnostic. No hidden copy of the previous acceleration structure."""
from clearance_run import M
def install(e):
    def f(name,x,y):M.edit(e,name,x,y)
    def t(x,y):f('domain.h',x,y)
    t('        atlas=[dev newBufferWithLength:bytes options:MTLResourceStorageModeShared];','''        nodes[0].hi.y=word(bytes/16);
        bytes+=16*(nodes.size()+4);
        atlas=[dev newBufferWithLength:bytes options:MTLResourceStorageModeShared];''')
    t('    void buildCells(', '    std::array<float4,4> previousCamera{};\n    void buildCells(')
    t('        if(!cells)return;','''        if(!cells)return;
        auto nodes=(Node*)atlas.contents;
        auto view=(float4*)nodes+bits(nodes[0].hi.y)+bits(nodes[0].hi.w);
        memcpy(view,previousCamera.data(),sizeof(previousCamera));
        float3 x=a.right.xyz,y=a.up.xyz,camZ=a.forward.xyz;
        previousCamera={v4(a.eye.xyz),v4(cross(y,camZ)),v4(cross(camZ,x)),v4(cross(x,y))};''')
    f('world.mm','queryCounts=[dev newBufferWithLength:4ull*W*H','queryCounts=[dev newBufferWithLength:48ull*1024*1024')
    t('        auto d=(float4*)(n+end);','''        auto d=(float4*)(n+end);
        auto motion=(float4*)n+bits(n[0].hi.y);
        n[0].hi.x=word(bits(n[0].hi.x)+1);
        n[0].hi.z=0;''')
    t('            d[r.shift].xyz=shift;', '''            float3 delta=d[r.shift].xyz-shift;
            float move=simd_length(delta)>0?simd_length(delta)+4e-6f*(1+simd_length(shift)+simd_length(d[r.shift].xyz)):0;
            motion[r.node].w=move;n[0].hi.z=std::max(float(n[0].hi.z),move);
            d[r.shift].xyz=shift;''')
    f('world.mm','memset(queryCounts.contents,0,queryCounts.length);','memset(queryCounts.contents,0,3*64*8192*sizeof(uint32_t));')
    f('world.mm','            check(queryCounts!=nil,@"count buffer");','''            check(queryCounts!=nil,@"count buffer");
            memset(queryCounts.contents,0,queryCounts.length);''')
    f('beams.metal','struct BeamReader {','struct BeamReader { bool tap; device atomic_uint *store;')
    f('beams.metal','BeamReader g={nullptr,atlas,','BeamReader g={false,nullptr,nullptr,atlas,')
    f('world.metal','BeamReader beams={counts+','BeamReader beams={all((uint2(h.clip.xy)&15u)==uint2(8)),counts,counts+')
    mark='inline float3 domainResponse('
    f('domain.metal',mark,(M.here/'clearance_history.metal').read_text().replace('// Local reprojection',(M.here/'clearance_local.metal').read_text())+'\n'+mark)
    f('domain.metal','        clearAudit(scene,a,light,firstClear,nextClear);','''        clearAudit(scene,a,light,firstClear,nextClear);
        clearHistory(scene,a,g,light,c0);''')
