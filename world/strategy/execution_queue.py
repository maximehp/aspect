"""Lower strict to a compact residual stream. One queue slot per possible input."""
from payable import M,need
def lower(e,n):
    need(n==256,'queue layout uses eight words')
    def h(a,b):M.edit(e,'world.mm',a,b)
    M.edit(e,'beams.metal','uint domainId,positiveKey;','uint domainId,positiveKey,job;device atomic_uint *counts;device uint *stream;')
    d=e/'domain.metal';s=d.read_text()
    i=s.index('inline float3 domainResponse(');j=s.index('    LiveSet open=allLive();',i)
    tail=s[j:]
    s=s[:i]+'''struct DeferredJob {uint key;PositiveSupport support;};
inline float3 pendingLight(instance_acceleration_structure scene,BeamReader g,SourceCap a,float radius,uint light,
                           uint shape,DomainMask m,DiskBank bank,PositiveSupport u){
'''+tail+s[i:j]+'''    if(shape==0&&!m.size){
        uint unknown=0;
        for(uint i=0;i<SW;i++)unknown+=popcount(u.possible.w[i]&~u.dark.w[i]);
        if(unknown){
            // Two ends of a single allocation. No overflow is possible
            // because each input contributes at most one job.
            uint dense=unknown>=128;
            uint rank=atomic_fetch_add_explicit(g.counts+dense,1u,memory_order_relaxed);
            uint index=dense?16588799u-rank:rank;
            device DeferredJob *out=reinterpret_cast<device DeferredJob*>(g.stream);
            out[index].key=2*g.positiveKey+light;out[index].support=u;
            return 0;
        }
    }
    return pendingLight(scene,g,a,radius,light,shape,m,bank,u);
}
inline float3 queuedResponse(instance_acceleration_structure scene,BeamReader g,SourceCap a,float radius,uint light){
    device DeferredJob *jobs=reinterpret_cast<device DeferredJob*>(g.stream);
    return pendingLight(scene,g,a,radius,light,0,DomainMask{},makeBank(g,a,radius),jobs[g.job].support);
}
'''
    d.write_text(s)
    # Clone the original sphere parameterization exactly. Only swap the consumer.
    d=e/'finite.metal';s=d.read_text()
    i=s.index('inline float3 sphereResponse(');j=s.index('    value=domainResponse(',i)
    d.write_text(s+'\n'+s[i:j].replace('sphereResponse(','queuedSphere(')+'''    value=queuedResponse(scene,g,a,radius,light);
#else
    value=0;
#endif
#else
    return 0;
#endif
    return intensity*((inside?1/r2:2/(d2*(1+c)))*invPi)*value;
}
''')
    d=e/'world.metal';s=d.read_text()
    i=s.index('kernel void executeLight(')
    pre=s[i:s.index('    if(!owner.read',i)].replace('uint2 xy [[thread_position_in_grid]]','device atomic_uint *counts [[buffer(10)]],device float4 *terms [[buffer(11)]],uint2 xy [[thread_position_in_grid]]')
    setup=s[s.index('    BeamReader g={',i):s.index('    float3 direct=0;',i)]+'    g.stream=visible;g.counts=counts;\n'
    expr=s[s.index('sphereResponse(',i):s.index('    float3 L=',i)].strip().rstrip(';')
    s=s[:i]+pre+'''    if(!owner.read(xy).x)return;
'''+setup+'''    for(uint i=0;i<uint(a.lightCount);i++)terms[2*id+i]=float4('''+expr+''',0);
}
kernel void queueSize(device uint *q [[buffer(10)]]){
    q[4]=(q[0]+q[1]+63)/64;q[5]=1;q[6]=1;
}
'''+pre.replace('executeLight','queueWork').replace('uint2 xy','uint slot')+'''
    uint nearCount=atomic_load_explicit(counts,memory_order_relaxed);
    uint farCount=atomic_load_explicit(counts+1,memory_order_relaxed);
    if(slot>=nearCount+farCount)return;
    uint job=slot<nearCount?slot:16588799u-(slot-nearCount);
    uint key=reinterpret_cast<device DeferredJob*>(visible)[job].key;
    uint2 xy=uint2((key/2)%3840,(key/2)/3840);
'''+setup+'''    g.job=job;uint i=key%2;
    terms[key]=float4('''+expr.replace('sphereResponse(','queuedSphere(')+''',0);
}
'''+pre.replace('executeLight','queueFinish')+'''
    if(!owner.read(xy).x)return;
    uint id=xy.x+3840*xy.y;
    float3 direct=terms[2*id].xyz;
    if(a.lightCount>1)direct+=terms[2*id+1].xyz;
    dst.write(float4(opticalDisplay(float3(points[id].base)+direct),1),xy);
}
'''
    d.write_text(s)
    h('records,masks;','records,masks,counts,terms;id<MTLComputePipelineState> sizeWork,work,display;')
    h('masks=[dev newBufferWithLength:4 options:MTLResourceStorageModePrivate];','''masks=[dev newBufferWithLength:NSUInteger(W)*H*136 options:MTLResourceStorageModePrivate];
            counts=[dev newBufferWithLength:32 options:MTLResourceStorageModeShared];
            terms=[dev newBufferWithLength:NSUInteger(W)*H*32 options:MTLResourceStorageModePrivate];
            check(counts&&terms,@"queue allocation");
            sizeWork=compute(@"queueSize");work=compute(@"queueWork");display=compute(@"queueFinish");''')
    h('for(auto op:{deferred,deliver})if(op){','''memset(counts.contents,0,32);
        for(auto op:{deferred,sizeWork,work,display}){''')
    h('[e dispatchThreads:MTLSizeMake(W,H,1) threadsPerThreadgroup:MTLSizeMake(8,8,1)];','''[e setBuffer:counts offset:0 atIndex:10];[e setBuffer:terms offset:0 atIndex:11];
            if(op==sizeWork)[e dispatchThreads:MTLSizeMake(1,1,1) threadsPerThreadgroup:MTLSizeMake(1,1,1)];
            else if(op==work)[e dispatchThreadgroupsWithIndirectBuffer:counts indirectBufferOffset:16 threadsPerThreadgroup:MTLSizeMake(64,1,1)];
            else [e dispatchThreads:MTLSizeMake(W,H,1) threadsPerThreadgroup:MTLSizeMake(8,8,1)];''')
    h('if(deliver&&op==deferred){','''if(op==work&&stages){
                boundary(cb,4,begin);auto q=static_cast<uint32_t*>(counts.contents);
                printf("tail_ms=%.6f sparse=%u dense=%u\\n",stageGPU[4],q[0],q[1]);
            }
            if(op==deferred){''')
