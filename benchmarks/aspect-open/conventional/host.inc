// Included inside the common player's initialization and encode scopes.
#ifdef COMP_INIT
    check(!audit,"retention audit unavailable in conventional modes");
    bool path=tier>=120,mapped=tier<110;
    int side=tier==101?2:tier==102?3:tier==111?3:5;
    int resolution=tier==101?512:768;
    unsigned offset=0,spp=tier==121?1:4;
    if(path&&getenv("PATH_SAMPLE_OFFSET")){
        char *end=nullptr;auto n=strtoul(getenv("PATH_SAMPLE_OFFSET"),&end,10);
        check(!*end&&n<=UINT_MAX-spp,"invalid sample offset");offset=unsigned(n);
    }
    logRow(@{@"type":@"algorithm",@"method":path?@"path":mapped?@"shadow maps":@"ray masks",
        @"spp":@(path?spp:1),@"offset":@(offset),@"panelSamples":@(path?1:side*side),
        @"shadowSize":@(mapped?resolution:0),@"diffuseRaysPerSiteSide":@(path?0:bounce),
        @"coneSamples":@(path?1:tier%10==1?4:16),@"maxScatters":@(path?(tier==121?4:8):0)});
    auto makePSO=[&](NSString *vs,NSString *ps){
        auto r=[MTLRenderPipelineDescriptor new];r.inputPrimitiveTopology=MTLPrimitiveTopologyClassTriangle;r.vertexFunction=[lib newFunctionWithName:vs];
        if(ps){
            r.fragmentFunction=[lib newFunctionWithName:ps];r.colorAttachments[0].pixelFormat=fmt;
            if(linear)r.colorAttachments[1].pixelFormat=MTLPixelFormatRGBA32Float;
            r.depthAttachmentPixelFormat=r.stencilAttachmentPixelFormat=ds;
        }else r.depthAttachmentPixelFormat=MTLPixelFormatDepth32Float;
        NSError *e=nil;auto pso=[dev newRenderPipelineStateWithDescriptor:r error:&e];
        check(pso!=nil,e.localizedDescription.UTF8String);return pso;
    };
    auto pipeline=makePSO(path?@"screen":@"project",path?@"paths":@"shade");
    auto shadowPSO=mapped?makePSO(@"shadow",nil):nil;
    auto direct=path?nil:compute(@"illuminate"),exchange=path?nil:compute(@"bounceLight");
    auto depthState=[&](int mode){
        MTLDepthStencilDescriptor *d=[MTLDepthStencilDescriptor new];d.depthCompareFunction=MTLCompareFunctionLess;d.depthWriteEnabled=YES;
        MTLStencilDescriptor *st=[MTLStencilDescriptor new];st.stencilCompareFunction=mode==2?MTLCompareFunctionEqual:MTLCompareFunctionAlways;
        st.depthStencilPassOperation=mode==1?MTLStencilOperationReplace:MTLStencilOperationKeep;d.frontFaceStencil=d.backFaceStencil=st;
        return [dev newDepthStencilStateWithDescriptor:d];
    };
    auto solid=depthState(0),water=depthState(1),fold=depthState(2);
    auto zd=[MTLDepthStencilDescriptor new];zd.depthCompareFunction=MTLCompareFunctionLess;zd.depthWriteEnabled=YES;
    auto lightDepth=[dev newDepthStencilStateWithDescriptor:zd];
    id<MTLTexture> maps=nil;
    if(!path){
        auto d=[MTLTextureDescriptor texture2DDescriptorWithPixelFormat:MTLPixelFormatDepth32Float width:mapped?resolution:1 height:mapped?resolution:1 mipmapped:NO];
        d.textureType=MTLTextureType2DArray;d.arrayLength=mapped?max(1,maxLights*side*side):1;
        d.storageMode=MTLStorageModePrivate;d.usage=MTLTextureUsageRenderTarget|MTLTextureUsageShaderRead;
        maps=[dev newTextureWithDescriptor:d];check(maps!=nil,"depth layers");
        for(int i=0;i<depth;i++)slots[i].buf[8]=buffer(mapped?16:4*sites*maxLights,true);
    }
#endif
#ifdef COMP_ENCODE
    if(mapped&&lights){
        auto r=[MTLRenderPassDescriptor renderPassDescriptor];r.renderTargetArrayLength=lights*side*side;
        r.depthAttachment.texture=maps;r.depthAttachment.loadAction=MTLLoadActionClear;
        r.depthAttachment.clearDepth=1;r.depthAttachment.storeAction=MTLStoreActionStore;
        auto e=[cb renderCommandEncoderWithDescriptor:r];[e setRenderPipelineState:shadowPSO];
        [e setDepthStencilState:lightDepth];[e setDepthBias:1 slopeScale:1.5 clamp:.002];
        for(int k:{0,1})[e setVertexBuffer:v.buf[k] offset:0 atIndex:k];
        [e drawPrimitives:MTLPrimitiveTypeTriangle vertexStart:0 vertexCount:6*(count+48*24) instanceCount:r.renderTargetArrayLength];
        [e endEncoding];
    }
    if(!path){
        auto e=[cb computeCommandEncoder];
        for(int k:{0,1,2,3,4,5,8})[e setBuffer:v.buf[k] offset:0 atIndex:k];
        [e setTexture:maps atIndex:0];
        [e setComputePipelineState:direct];[e dispatchThreads:MTLSizeMake(sites,1,1) threadsPerThreadgroup:MTLSizeMake(64,1,1)];
        [e setComputePipelineState:exchange];[e dispatchThreads:MTLSizeMake(2*sites,1,1) threadsPerThreadgroup:MTLSizeMake(64,1,1)];
        [e endEncoding];
    }
        auto pass=[MTLRenderPassDescriptor renderPassDescriptor];auto col=pass.colorAttachments[0];col.texture=live?drawable.texture:v.color;col.loadAction=MTLLoadActionClear;col.clearColor=MTLClearColorMake(0,0,0,1);col.storeAction=MTLStoreActionStore;
        if(linear){auto c=pass.colorAttachments[1];c.texture=v.linear;c.loadAction=MTLLoadActionClear;c.clearColor=MTLClearColorMake(0,0,0,1);c.storeAction=MTLStoreActionStore;}
        pass.depthAttachment.texture=pass.stencilAttachment.texture=z;pass.depthAttachment.loadAction=pass.stencilAttachment.loadAction=MTLLoadActionClear;
        pass.depthAttachment.storeAction=pass.stencilAttachment.storeAction=MTLStoreActionDontCare;
        auto enc=[cb renderCommandEncoderWithDescriptor:pass];[enc setRenderPipelineState:pipeline];
        for(int k:{0,1,6})[enc setVertexBuffer:v.buf[k] offset:0 atIndex:k];
        for(int k:{0,1,2,4,8})[enc setFragmentBuffer:v.buf[k] offset:0 atIndex:k];
        if(path){simd_uint2 batch={offset,spp};[enc setFragmentBytes:&batch length:sizeof batch atIndex:7];[enc drawPrimitives:MTLPrimitiveTypeTriangle vertexStart:0 vertexCount:3];}
        else{[enc setFragmentTexture:maps atIndex:0];
        [enc setStencilReferenceValue:1];
        auto draw=[&](int reflected,int kind,int first,int n){
            if(!n)return;simd_int2 m={reflected,kind};[enc setVertexBytes:&m length:sizeof m atIndex:7];
            [enc drawPrimitives:MTLPrimitiveTypeTriangle vertexStart:first*6 vertexCount:n*6];
        };
        for(int r=0;r<=(tier>=4);r++){
            [enc setViewport:MTLViewport{0,0,W,H,r?0.:.5,r?.49:1.}];[enc setDepthStencilState:r?fold:solid];
            draw(r,0,0,mirror);draw(r,0,mirror+1,count-mirror-1);draw(r,1,0,lon*lon/2);
            if(!r){[enc setDepthStencilState:water];draw(0,2,0,1);}
        }
        }
        [enc endEncoding];
#endif
