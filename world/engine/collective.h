// Included in Engine. The caller completes each packet before reusing
// this queue. The counter remains on the GPU until ordinary completion.
struct Collective {
    int mode=0,rings=64,limit=65536,clear=0;
    id<MTLBuffer> jobs,results,args;
    id<MTLComputePipelineState> size,evaluate,deliver;
    double gpu[5]{};
} arcs;

void prepareArcs(){
    arcs.size=compute(@"arcSize");arcs.evaluate=compute(@"arcEvaluate");
    if(arcs.mode!=3)arcs.deliver=compute(@"arcDeliver");
    check(arcs.evaluate.threadExecutionWidth==32,@"collective integration needs 32-wide SIMD");
    arcs.args=[dev newBufferWithLength:32 options:MTLResourceStorageModeShared];
    arcs.jobs=[dev newBufferWithLength:320ull*arcs.limit options:MTLResourceStorageModePrivate];
    arcs.results=[dev newBufferWithLength:arcs.mode==3?16:16ull*arcs.limit options:MTLResourceStorageModePrivate];
    check(arcs.args&&arcs.jobs&&arcs.results,@"collective queue allocation");
    printf("collective_mode=%d collective_rings=%d collective_limit=%d collective_bytes=%lu\n",
           arcs.mode,arcs.rings,arcs.limit,(unsigned long)(arcs.args.length+arcs.jobs.length+arcs.results.length));
}
// Instrumented runs force separated completions, never used for throughput.
void arcBoundary(id<MTLCommandBuffer> __strong &cb,int slot){
    if(!stages)return;
    [cb commit];[cb waitUntilCompleted];
    check(cb.status==MTLCommandBufferStatusCompleted,cb.error.description?:@"collective stage");
    arcs.gpu[slot]=1000*(cb.GPUEndTime-cb.GPUStartTime);
    cb=[queue commandBuffer];
}
void finishArcs(id<MTLCommandBuffer> __strong &cb,Texture dst){
    arcBoundary(cb,2); // ordinary fallback, shading and sparse append
    auto e=[cb computeCommandEncoder];
    e.label=@"Compact dispatch dimensions";
    [e setComputePipelineState:arcs.size];
    [e setBuffer:arcs.args offset:0 atIndex:0];
    [e dispatchThreadgroups:MTLSizeMake(1,1,1) threadsPerThreadgroup:MTLSizeMake(1,1,1)];
    [e endEncoding];
    arcBoundary(cb,3);
    for(int phase=0;phase<(arcs.mode==3?1:2);phase++){
        auto q=[cb computeCommandEncoder];
        q.label=phase?@"Sparse linear-light delivery":@"Collective aperture integration";
        [q setComputePipelineState:phase?arcs.deliver:arcs.evaluate];
        [q setBuffer:arcs.args offset:0 atIndex:0];
        [q setBuffer:arcs.jobs offset:0 atIndex:1];
        [q setBuffer:arcs.results offset:0 atIndex:4];
        if(!phase){
            [q setBytes:&a length:sizeof(a) atIndex:2];
            [q setAccelerationStructure:rays.top atBufferIndex:3];
            for(id<MTLAccelerationStructure> tree in rays.groups)[q useResource:tree usage:MTLResourceUsageRead];
        }
        if(phase||arcs.mode==3)[q setTexture:dst atIndex:0];
        [q dispatchThreadgroupsWithIndirectBuffer:arcs.args indirectBufferOffset:(phase||arcs.mode==1)?16:4
                             threadsPerThreadgroup:MTLSizeMake(32,1,1)];
        [q endEncoding];
        if(!phase&&arcs.mode!=3)arcBoundary(cb,4);
    }
}
void reportArcs(id<MTLCommandBuffer> cb){
    uint32_t attempted=*static_cast<uint32_t*>(arcs.args.contents);
    printf("arc_attempted=%u arc_queued=%u\n",attempted,std::min(attempted,uint32_t(arcs.limit)));
    if(stages)printf("arc_ms %.6f %.6f %.6f %.6f %.6f %.6f\n",arcs.gpu[0],arcs.gpu[1],arcs.gpu[2],
        arcs.gpu[3],arcs.gpu[4],1000*(cb.GPUEndTime-cb.GPUStartTime));
}
