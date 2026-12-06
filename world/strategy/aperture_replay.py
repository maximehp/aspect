"""Disposable instrumented build. No capture buffers or probe branches in product timings."""
import subprocess,re
from finite import run,np,need,log

def install(d,extend=None):
    def edit(name,old,new):
        p=d/name;s=p.read_text()
        need(s.count(old)==1,'replay anchor '+old)
        p.write_text(s.replace(old,new))
    edit('beams.metal','struct BeamReader {','struct BeamReader {\n    device float4 *record;')
    edit('world.metal','fragment float4 shade(GradIn h [[stage_in]],','fragment float4 shade(GradIn h [[stage_in]], device float4 *records [[buffer(20)]],')
    edit('world.metal','BeamReader beams={atlas,vertices,indices,starts,batches','''uint2 pixel=uint2(h.clip.xy);
    uint2 tile=pixel/32,local=pixel%32;
    device float4 *slot=all(local<16)?records+6*((tile.y*16+local.y)*1920+tile.x*16+local.x):nullptr;
    BeamReader beams={slot,atlas,vertices,indices,starts,batches''')
    edit('finite.metal','    float3 d=centre-p;','''    if(g.record!=nullptr&&light==0&&g.record[0].w==0){
        g.record[0]=float4(p,1);g.record[1]=float4(N,aa);g.record[2]=float4(V,0);
        g.record[3]=float4(plane,0);g.record[4]=float4(diffuse,0);g.record[5]=float4(f0,0);
    }
    float3 d=centre-p;''')
    with (d/'finite.metal').open('a') as f:f.write('''
kernel void replay(uint2 pos [[thread_position_in_grid]],constant Frame &a [[buffer(0)]],
 device float4 *records [[buffer(1)]],device float4 *out [[buffer(2)]],
 instance_acceleration_structure scene [[buffer(3)]],device const uint *table [[buffer(4)]],
 device const Vertex *v [[buffer(5)]],device const uint *ix [[buffer(6)]],
 device const uint *starts [[buffer(7)]],device const HitBatch *b [[buffer(8)]]){
    uint i=pos.y*1920+pos.x;
    device float4 *s=records+6*i;
    BeamReader g={nullptr,table,v,ix,starts,b};
    float3 L=0;
    if(s[0].w!=0)for(uint j=0;j<uint(a.lightCount);j++)
        L+=sphereResponse(scene,g,false,j,a.light[j].xyz,a.lampOptions[j].w,a.power[j].rgb,
            s[0].xyz,s[1].xyz,s[2].xyz,s[3].xyz,s[4].xyz,s[5].xyz,s[1].w);
    out[i]=float4(L,s[0].w);
}
''')
    edit('world.mm','    bool needsDepth() const','''    id<MTLComputePipelineState> play;
    id<MTLBuffer> records,colors;
    void replay(bool rebuild){
        auto cb=[queue commandBuffer];
        if(rebuild)beams.apertureFrame(cb,a,batches,vertices,indices);
        auto e=[cb computeCommandEncoder];
        [e setComputePipelineState:play];[e setBytes:&a length:sizeof(a) atIndex:0];
        [e setAccelerationStructure:rays.top atBufferIndex:3];
        for(id<MTLAccelerationStructure> obj:rays.groups)[e useResource:obj usage:MTLResourceUsageRead];
        [e setBuffer:records offset:0 atIndex:1];[e setBuffer:colors offset:0 atIndex:2];
        [e setBuffer:beams.atlas offset:0 atIndex:4];
        [e setBuffer:vertices offset:0 atIndex:5];[e setBuffer:indices offset:0 atIndex:6];
        [e setBuffer:hits.starts offset:0 atIndex:7];[e setBuffer:hits.records offset:0 atIndex:8];
        [e dispatchThreads:MTLSizeMake(1920,1088,1) threadsPerThreadgroup:MTLSizeMake(16,8,1)];
        [e endEncoding];[cb commit];[cb waitUntilCompleted];check(cb.status==MTLCommandBufferStatusCompleted,@"replay failed");
        auto p=(float4*)colors.contents;double sum=0,n=0;
        for(int j=0;j<1920*1088;j++){sum+=p[j].x;n+=p[j].w;}
        printf("replay %d %.7f %.0f %.9g\\n",rebuild,(cb.GPUEndTime-cb.GPUStartTime)*1e3,n,sum);
    }
    bool needsDepth() const''')
    edit('world.mm','        double visibilityBegin=us();','''        play=compute(@"replay");
        records=[dev newBufferWithLength:1920*1088*96 options:MTLResourceStorageModeShared];
        colors=[dev newBufferWithLength:1920*1088*16 options:MTLResourceStorageModeShared];
        check(records&&colors,@"replay allocation");
        double visibilityBegin=us();''')
    edit('world.mm','            [enc setFragmentBuffer:beams.atlas','            [enc setFragmentBuffer:records offset:0 atIndex:20];\n            [enc setFragmentBuffer:beams.atlas')
    edit('world.mm','        auto cb=engine.encode(', '        memset(engine.records.contents,0,engine.records.length);\n        auto cb=engine.encode(')
    edit('world.mm','        engine.beams.collect();','        engine.replay(false);if(engine.aperture)engine.replay(true);\n        engine.beams.collect();')
    if extend is not None:extend(edit)
    subprocess.run(['sh',d/'build.sh'],check=True)

def bench(e,d):
    install(e.parent)
    for k in ('opaque16','class16','cap16','opaque64','cap64'):
        s=subprocess.check_output([e,*run.MODES[k].split(),'--scene',d/'sphere/scene.json','--count','17','--out',d/('replay'+k)],text=True)
        for rebuild in ((0,) if k.startswith('opaque') else (0,1)):
            a=np.array(re.findall(rf'^replay {rebuild} (\S+) (\S+) (\S+)',s,re.M),float)
            need(len(a)==17 and np.isfinite(a).all() and (a[:,1]>0).all(),'empty replay')
            log('replay excluding first',k,'rebuild',rebuild,a[1:].mean(0),np.percentile(a[1:,0],[50,95]))
