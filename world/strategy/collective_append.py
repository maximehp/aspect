"""Replay actual admitted records, isolating dense copy and reservation costs."""
from moment import edit
import persistent

def install(d):
    # Same record size and indexing as the reader. Distinct output is
    # temporary. No result in this diagnostic can reach a display.
    p=d/'collective.metal'
    p.write_text(p.read_text()+'''
#ifdef ARC_MODE
kernel void appendPrice(device uint *args [[buffer(0)]],device const ArcJob *input [[buffer(1)]],
                        device ArcJob *out [[buffer(2)]],constant uint &reserve [[buffer(3)]],
                        uint i [[thread_position_in_grid]]){
    if(i>=min(args[0],uint(ARC_LIMIT)))return;
    uint slot=reserve?atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(args+7),1u,memory_order_relaxed):i;
    out[slot]=input[i];
}
#endif
''')
    h='collective.h'
    edit(d,h,'    id<MTLBuffer> jobs,results,args;','''    id<MTLBuffer> jobs,results,args,scratch;
    id<MTLComputePipelineState> price;''')
    edit(d,h,'    arcs.size=compute(','''    arcs.price=compute(@"appendPrice");
    arcs.scratch=[dev newBufferWithLength:320ull*arcs.limit options:MTLResourceStorageModePrivate];
    check(arcs.scratch!=nil,@"append scratch");
    arcs.size=compute(''')
    edit(d,h,'    if(stages)printf("arc_ms',r'''    double sum[2]={};
    auto *args=static_cast<uint32_t*>(arcs.args.contents);
    for(uint32_t j=0;j<6;j++){
        uint32_t mode=(j^(j>>1))&1;
        args[7]=0;
        auto command=[queue commandBuffer];
        auto e=[command computeCommandEncoder];
        [e setComputePipelineState:arcs.price];
        [e setBuffer:arcs.args offset:0 atIndex:0];
        [e setBuffer:arcs.jobs offset:0 atIndex:1];
        [e setBuffer:arcs.scratch offset:0 atIndex:2];
        [e setBytes:&mode length:4 atIndex:3];
        [e dispatchThreadgroupsWithIndirectBuffer:arcs.args indirectBufferOffset:16 threadsPerThreadgroup:MTLSizeMake(32,1,1)];
        [e endEncoding];[command commit];[command waitUntilCompleted];
        check(command.status==MTLCommandBufferStatusCompleted,command.error.description?:@"append price");
        check(args[7]==(mode?std::min(args[0],uint32_t(arcs.limit)):0),@"lost reservation");
        if(j>=2)sum[mode]+=500*(command.GPUEndTime-command.GPUStartTime);
    }
    printf("append_ms %.8f %.8f\n",sum[0],sum[1]);
    if(stages)printf("arc_ms''')
    persistent.host(d/'world')
