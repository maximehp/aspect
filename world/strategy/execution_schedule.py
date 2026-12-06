"""Detached compute lowering for the opaque direct-only hard packet."""
from payable import M,here,need
def lower(e,v,n):
    pair=v=='J'
    need(not pair or n==256,'mask replay uses exactly eight words')
    def wm(a,b):M.edit(e,'world.mm',a,b)
    def ms(a,b):M.edit(e,'world.metal',a,b)
    wm('    check(!cameraOwner||!noOwner,','    check(hard&&port<0&&!interactive&&!bounce&&noReflect&&noGlass&&cameraOwner&&sourceMethod==36&&policy==4&&!exercise,@"detached requires direct opaque hard 36 policy 4");\n    check(!cameraOwner||!noOwner,')
    wm('if(emitterCount)a.lampOptions[i].w=number(point[@"radius"]?:@0);','if(emitterCount)a.lampOptions[i].w=number(point[@"radius"]?:@0);check(a.lampOptions[i].w>0&&a.lightCount<=2,@"one or two spheres required");')
    wm('if(arcs.mode&&arcs.mode!=4&&fmt==color&&shared)','if(fmt==color&&shared)')
    wm('double stageGPU[3]{},stageWall[3]{};', '''id<MTLBuffer> records,masks;
    id<MTLComputePipelineState> deferred,deliver;
    double stageGPU[5]{},stageWall[5]{};''')
    wm('owners=texture(MTLPixelFormatR32Uint,W,H);','''owners=texture(MTLPixelFormatR32Uint,W,H);
            records=[dev newBufferWithLength:NSUInteger(W)*H*80 options:MTLResourceStorageModePrivate];
            masks=[dev newBufferWithLength:MASKSIZE options:MTLResourceStorageModePrivate];
            check(records&&masks,@"execution allocation");
            deferred=compute(@"executeLight");
            DELIVER
            for(auto op:{deferred,deliver})if(op)printf("resource=%s width=%lu maximum=%lu static=%lu\\n",op.label.UTF8String?:"kernel",op.threadExecutionWidth,op.maxTotalThreadsPerThreadgroup,op.staticThreadgroupMemoryLength);'''.replace('MASKSIZE','NSUInteger(W)*H*64' if pair else '4').replace('DELIVER','deliver=compute(@"deliverLight");' if pair else ''))
    wm('if(resolve)[enc setFragmentTexture:owners atIndex:12];','if(resolve){[enc setFragmentTexture:owners atIndex:12];[enc setFragmentBuffer:records offset:0 atIndex:28];}')
    wm('raster(cb,-1,dst);return cb;', '''raster(cb,-1,dst);
        boundary(cb,3,begin);
        if(stages)printf("pack_gpu_ms=%.6f\\n",stageGPU[3]);
        for(auto op:{deferred,deliver})if(op){
            auto e=[cb computeCommandEncoder];
            [e setComputePipelineState:op];
            [e setBytes:&a length:sizeof(a) atIndex:0];
            for(auto pair:std::initializer_list<std::pair<int,id<MTLBuffer>>>{{1,beams.atlas},{3,beams.domain.history},{4,vertices},{5,indices},{6,hits.starts},{7,hits.records},{8,records},{9,masks}})
                [e setBuffer:pair.second offset:0 atIndex:pair.first];
            [e setAccelerationStructure:rays.top atBufferIndex:2];
            for(id<MTLAccelerationStructure> tree in rays.groups)[e useResource:tree usage:MTLResourceUsageRead];
            [e setTexture:owners atIndex:0];[e setTexture:dst atIndex:1];
            [e dispatchThreads:MTLSizeMake(W,H,1) threadsPerThreadgroup:MTLSizeMake(8,8,1)];
            [e endEncoding];
            if(deliver&&op==deferred){
                boundary(cb,4,begin);
                if(stages)printf("class_gpu_ms=%.6f\\n",stageGPU[4]);
            }
        }
        return cb;''')
    ms('// The second pass has read-only depth.', 'struct ExecPoint {packed_float3 p,n,v,plane,diffuse,f0,base;float aa,alpha,optical;};\n// The second pass has read-only depth.')
    ms('fragment float4 shade(GradIn h [[stage_in]],','''// Seven triples fit in 24 floats with one alpha and one power.
fragment float4 shade(GradIn h [[stage_in]],device ExecPoint *receivers [[buffer(28)]],''')
    # Both hard packet paths use the same display curve.
    wm('NSUInteger(W)*H*80','NSUInteger(W)*H*96')
    ms('if(opticalLaw==2)c*=t.sample(tex,v.uv,gradient2d(dx,dy)).rgb;','''if(opticalLaw==2)c*=t.sample(tex,v.uv,gradient2d(dx,dy)).rgb;
        float3 eyeDir=normalize(a.eye.xyz-v.p),surf=normalize(v.n);
        if(dot(v.n,eyeDir)<0)surf=-surf;
        if(!quad_is_helper_thread())receivers[beams.positiveKey]=ExecPoint{v.p,surf,eyeDir,plane,c,float3(.04f),b.emission.rgb+a.ambient.rgb*(c+.04f),b.mrc.x,1,1};
        return 0;''')
    ms('    L+=pointResponse(v.p,N,V,diffuse,f0,r,a,z,scene,plane MASK_PASS PRIMARY_BEAM);','''    if(!quad_is_helper_thread())receivers[beams.positiveKey]=ExecPoint{v.p,N,V,plane,diffuse,f0,L,r*r*r*r,1,0};
    return 0;''')
    code=(here/'execution_schedule.metal').read_text()
    if pair:
        M.edit(e,'beams.metal','uint domainId,positiveKey;','uint domainId,positiveKey,phase;device uint *visible;')
        path=e/'domain.metal'
        src=path.read_text()
        i=src.index('    DomainMask m={};',src.index('inline float3 domainResponse('))
        src=src[:i]+'''    device LiveSet *out=reinterpret_cast<device LiveSet*>(g.visible)+2*g.positiveKey+light;
    if(g.phase)return price(a,makeBank(g,a,radius),*out,sourceHash(g.positiveKey+light*0x9e3779b9u+SHIFT));
    *out=absent();
'''+src[i:]
        path.write_text(src.replace('return price(a,bank,open,sourceHash(g.positiveKey+light*0x9e3779b9u+SHIFT));','*out=open;return 0;'))
    for op in range(1+int(pair)):
        body=code.replace('EXEC_NAME',['executeLight','deliverLight'][op]).replace('EXEC_PHASE',f'g.phase={op};g.visible=visible;' if pair else '').replace('EXEC_WRITE','' if pair and not op else 'dst.write(float4(tone,v.alpha),xy);')
        with (e/'world.metal').open('a') as f:f.write('\n'+body)
    if v=='W':
        need(n<=256,'one bank per wave')
        M.edit(e,'beams.metal','uint domainId,positiveKey;','uint domainId,positiveKey,waveIndex;')
        path=e/'domain.metal';src=path.read_text()
        path.write_text(src[:src.index('    DomainMask m={};',src.index('inline float3 domainResponse('))]+(here/'execution_wave.metal').read_text())
        ms('uint2 xy [[thread_position_in_grid]]){','uint2 xy [[threadgroup_position_in_grid]],uint lane [[thread_index_in_simdgroup]]){')
        ms('    g.positiveKey=id;','    g.waveIndex=lane;g.positiveKey=id;')
        ms('dst.write(float4(tone,v.alpha),xy);','if(!lane)dst.write(float4(tone,v.alpha),xy);')
        wm('[e dispatchThreads:MTLSizeMake(W,H,1) threadsPerThreadgroup:MTLSizeMake(8,8,1)];','check(op.threadExecutionWidth==32,@"wave width");[e dispatchThreadgroups:MTLSizeMake(W,H,1) threadsPerThreadgroup:MTLSizeMake(32,1,1)];')

def ordinary(e,v,n):
    # Start from S (or already assembled G), with no learned state,
    # classification, atlas changes, construction or storage charged.
    lower(e,v,n)
    M.edit(e,'world.metal','    g.domainId=1+xy.x/16+240*(xy.y/16);\n    g.positiveKey=id;g.history=history;g.primaryClear=true;\n    g.quadrant=((xy.x>>3)&1u)|((xy.y>>2)&2u);','')
    path=e/'world.metal'
    path.write_text(path.read_text().replace('receivers[beams.positiveKey]','receivers[uint(h.clip.x)+3840*uint(h.clip.y)]'))
    M.edit(e,'world.mm','{3,beams.domain.history}','{3,masks}')
    M.edit(e,'world.mm','cameraOwner&&sourceMethod==36&&policy==4&&!exercise','cameraOwner&&emitterCount&&!exercise')

def compact(e):
    # Keep every independent float32 coefficient. Eye, output alpha and
    # tone map are fixed functions of existing state in the hard packet.
    ms=lambda a,b:M.edit(e,'world.metal',a,b)
    ms('p,n,v,plane,diffuse,f0,base;float aa,alpha,optical;', 'p,n,plane,diffuse,f0,base;float aa;')
    ms('v.p,surf,eyeDir,plane','v.p,surf,plane')
    ms('b.mrc.x,1,1};','b.mrc.x};')
    ms('v.p,N,V,plane,diffuse,f0,L,r*r*r*r,1,0};','v.p,N,plane,diffuse,f0,L,r*r*r*r};')
    ms('v.p,v.n,v.v,v.plane','v.p,v.n,normalize(a.eye.xyz-float3(v.p)),v.plane')
    ms('float4(tone,v.alpha)','float4(tone,1)')
    M.edit(e,'world.mm','NSUInteger(W)*H*96','NSUInteger(W)*H*76')

def ordinary_wave(e):
    # Nearby directions in a single SIMD group, otherwise identical S.
    M.edit(e,'beams.metal','device const HitBatch *b;\n#ifdef BINARY_MESH','device const HitBatch *b; uint waveIndex;\n#ifdef BINARY_MESH')
    M.edit(e,'world.metal','uint2 xy [[thread_position_in_grid]]){','uint2 xy [[threadgroup_position_in_grid]],uint lane [[thread_index_in_simdgroup]]){')
    M.edit(e,'world.metal','    ExecPoint v=points[id];','    g.waveIndex=lane;ExecPoint v=points[id];')
    M.edit(e,'world.metal','dst.write(float4(tone,v.alpha),xy);','if(!lane)dst.write(float4(tone,v.alpha),xy);')
    M.edit(e,'finite.metal','for(uint j=0;j<EMITTER_COUNT;j++){','for(uint j=g.waveIndex;j<EMITTER_COUNT;j+=32){')
    M.edit(e,'finite.metal','*invPi/EMITTER_COUNT)*L;','*invPi/EMITTER_COUNT)*simd_sum(L);')
    M.edit(e,'world.mm','[e dispatchThreads:MTLSizeMake(W,H,1) threadsPerThreadgroup:MTLSizeMake(8,8,1)];','check(op.threadExecutionWidth==32,@"wave width");[e dispatchThreadgroups:MTLSizeMake(W,H,1) threadsPerThreadgroup:MTLSizeMake(32,1,1)];')

def fullscreen(e):
    """Same material buffer and same consumer inside one full-screen primitive."""
    def ms(a,b):M.edit(e,'world.metal',a,b)
    ms('kernel void executeLight(','vertex float4 coverVertex(uint i [[vertex_id]]){return float4(i==1?3:-1,i==2?3:-1,0,1);}\nfragment float4 executeLight(')
    ms(',texture2d<float,access::write> dst [[texture(1)]],',',')
    ms('uint2 xy [[thread_position_in_grid]]){\n    if(!owner.read(xy).x)return;', 'float4 pixel [[position]]){uint2 xy=uint2(pixel.xy);if(!owner.read(xy).x){discard_fragment();return 0;}')
    ms('dst.write(float4(tone,v.alpha),xy);','return float4(tone,v.alpha);')
    path=e/'world.mm';s=path.read_text()
    s=s.replace('id<MTLBuffer> records,masks;', 'id<MTLBuffer> records,masks;id<MTLRenderPipelineState> screen;')
    s=s.replace('deferred=compute(@"executeLight");','''auto fd=[MTLRenderPipelineDescriptor new];
            fd.vertexFunction=[lib newFunctionWithName:@"coverVertex"];
            fd.fragmentFunction=[lib newFunctionWithName:@"executeLight"];
            fd.colorAttachments[0].pixelFormat=color;
            NSError *failure=nil;screen=[dev newRenderPipelineStateWithDescriptor:fd error:&failure];
            check(screen!=nil,failure.description);''')
    i=s.index('        for(auto op:{deferred,deliver})if(op){')
    j=s.index('        return cb;',i)
    path.write_text(s[:i]+'''        auto pass=[MTLRenderPassDescriptor renderPassDescriptor];
        auto out=pass.colorAttachments[0];
        out.texture=dst;out.loadAction=MTLLoadActionLoad;out.storeAction=MTLStoreActionStore;
        auto e=[cb renderCommandEncoderWithDescriptor:pass];
        [e setRenderPipelineState:screen];[e setFragmentBytes:&a length:sizeof(a) atIndex:0];
        for(auto pair:std::initializer_list<std::pair<int,id<MTLBuffer>>>{{1,beams.atlas},{3,beams.domain.history},{4,vertices},{5,indices},{6,hits.starts},{7,hits.records},{8,records},{9,masks}})
            [e setFragmentBuffer:pair.second offset:0 atIndex:pair.first];
        [e setFragmentAccelerationStructure:rays.top atBufferIndex:2];
        for(id<MTLAccelerationStructure> tree in rays.groups)[e useResource:tree usage:MTLResourceUsageRead stages:MTLRenderStageFragment];
        [e setFragmentTexture:owners atIndex:0];[e drawPrimitives:MTLPrimitiveTypeTriangle vertexStart:0 vertexCount:3];
        [e endEncoding];
'''+s[j:])

def strips(e,rows):
    """Reuse one full-precision band. Keep all depth and history through the last band."""
    need(2160%rows==0 and not rows%16,'whole 16-row tiles')
    compact(e)
    def h(a,b):M.edit(e,'world.mm',a,b)
    h('NSUInteger(W)*H*76',f'NSUInteger(W)*{rows}*76')
    h('    void raster(id<MTLCommandBuffer> cb,int face,Texture dst,bool identify=false){','    unsigned yBase=0;\n    void raster(id<MTLCommandBuffer> cb,int face,Texture dst,bool identify=false){')
    h('if(resolve)dz.loadAction=MTLLoadActionLoad;', 'if(resolve){dz.loadAction=MTLLoadActionLoad;dz.storeAction=MTLStoreActionStore;}')
    h('c.loadAction=MTLLoadActionClear;c.storeAction=MTLStoreActionStore;', 'c.loadAction=resolve&&yBase?MTLLoadActionLoad:MTLLoadActionClear;c.storeAction=MTLStoreActionStore;')
    h('if(resolve){[enc setFragmentTexture:owners atIndex:12];',f'if(resolve){{[enc setScissorRect:MTLScissorRect{{0,yBase,W,{rows}}}];[enc setFragmentTexture:owners atIndex:12];')
    h('        raster(cb,-1,dst);\n        boundary(cb,3,begin);',f'        check(!stages,@"use whole-image stage control");for(yBase=0;yBase<H;yBase+={rows}){{raster(cb,-1,dst);\n        boundary(cb,3,begin);')
    h('[e dispatchThreads:MTLSizeMake(W,H,1) threadsPerThreadgroup:MTLSizeMake(8,8,1)];',f'[e setBytes:&yBase length:sizeof(yBase) atIndex:11];[e dispatchThreads:MTLSizeMake(W,{rows},1) threadsPerThreadgroup:MTLSizeMake(8,8,1)];')
    h('        return cb;\n    }\n','        }yBase=0;return cb;\n    }\n')
    d=e/'world.metal';src=d.read_text()
    need(src.count('receivers[beams.positiveKey]')==2,'band stores')
    d.write_text(src.replace('receivers[beams.positiveKey]',f'receivers[beams.positiveKey%(3840u*{rows}u)]'))
    M.edit(e,'world.metal','uint2 xy [[thread_position_in_grid]]){','constant uint &yBase [[buffer(11)]],uint2 bandXY [[thread_position_in_grid]]){uint2 xy=bandXY+uint2(0,yBase);')
    M.edit(e,'world.metal','ExecPoint v=points[id];','ExecPoint v=points[id-3840*yBase];')
