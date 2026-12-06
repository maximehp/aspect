// Shared native pose decoder and renderer used in host and isolated replay.
unique_ptr<Engine> engine;
NSMutableArray *previousTransforms;
NSArray *previousMaterials;
unsigned frame=0;
NSString *render(uint64_t q,uint64_t t,NSString *source,NSString *scene,NSString *message){
    if(!q&&!t){engine.reset();previousMaterials=nil;previousTransforms=nil;frame=0;return @"{}";}
    double begin=us();
    id<MTLCommandQueue> queue=(__bridge id<MTLCommandQueue>)reinterpret_cast<void*>(q);
    Texture target=(__bridge Texture)reinterpret_cast<void*>(t);
    check(queue&&target&&queue.device==target.device&&target.width==W&&target.height==H&&
          target.pixelFormat==albedo&&(target.usage&MTLTextureUsageRenderTarget),@"incompatible Metal destination");
    if(!engine){
        auto e=make_unique<Engine>();
        e->dev=queue.device;e->queue=queue;
        auto flag=[](const char *name){auto v=getenv(name);return v&&!strcmp(v,"1");};
        e->liveSpecialize=!getenv("ASPECT_LIVE_SPECIALIZE")||flag("ASPECT_LIVE_SPECIALIZE");
        e->skipDark=flag("ASPECT_LIVE_SKIP_DARK");
        e->packDark=flag("ASPECT_LIVE_PACK_DARK");
        check(!e->skipDark||!e->packDark,@"choose one donor policy");
        const char *route=getenv("ASPECT_HARD_RAYS");
        check(!route||!strcmp(route,"0")||!strcmp(route,"1"),@"ASPECT_HARD_RAYS must be 0 or 1");
        e->liveHard=!route||flag("ASPECT_HARD_RAYS");
        e->orderedLandings=e->queryLandings=e->liveHard;
        e->cameraOwner=flag("ASPECT_LIVE_OWNER");
        startLive(*e,source,scene,true,true,true,true,0);
        engine=std::move(e);
    }
    double loaded=us();
    auto &e=*engine;
    check(e.queue==queue,@"device queue changed");
    NSError *err=nil;
    NSDictionary *pose=[NSJSONSerialization JSONObjectWithData:[message dataUsingEncoding:NSUTF8StringEncoding] options:0 error:&err];
    check([pose isKindOfClass:NSDictionary.class],err.description?:@"expected pose");
    if(pose[@"transforms"]){
        previousTransforms=[pose[@"transforms"] mutableCopy];
    } else {
        NSDictionary *changes=pose[@"changed_transforms"];
        check(previousTransforms&&[changes isKindOfClass:NSDictionary.class],@"missing initial placements");
        for(NSString *key in changes){
            NSInteger slot=key.integerValue;
            check(slot>=0&&NSUInteger(slot)<previousTransforms.count,@"invalid placement update");
            previousTransforms[slot]=changes[key];
        }
        NSMutableDictionary *full=[pose mutableCopy];
        [full removeObjectForKey:@"changed_transforms"];
        full[@"transforms"]=previousTransforms;
        pose=full;
    }
    if([pose[@"same_materials"] boolValue]){
        check(previousMaterials!=nil&&!pose[@"material_overrides"],@"missing or conflicting material update");
        NSMutableDictionary *full=[pose mutableCopy];
        [full removeObjectForKey:@"same_materials"];
        full[@"material_overrides"]=previousMaterials;
        pose=full;
    }else previousMaterials=pose[@"material_overrides"];
    double parsed=us();
    e.updateLive(pose);double updated=us();
    // The pinned host submits its draw after frame_pre_draw on this same
    // queue. Wait before returning to protect reused CPU-visible frame data.
    auto cb=e.encode(target);
    [cb commit];double submitted=us();[cb waitUntilCompleted];double done=us();
    check(cb.status==MTLCommandBufferStatusCompleted,cb.error.description?:@"live GPU failure");
    struct rusage ru{};getrusage(RUSAGE_SELF,&ru);
    // Untimed replay only. Read the complete pre-composite store, then discard.
    NSString *digest=@"", *state=@"";
    if(getenv("ASPECT_AUDIT_STORE")){
        auto buf=[e.dev newBufferWithLength:W*H*4 options:MTLResourceStorageModeShared];
        check(buf!=nil,@"audit buffer");
        auto copy=[queue commandBuffer];auto blit=[copy blitCommandEncoder];
        [blit copyFromTexture:target sourceSlice:0 sourceLevel:0 sourceOrigin:MTLOriginMake(0,0,0)
            sourceSize:MTLSizeMake(W,H,1) toBuffer:buf destinationOffset:0 destinationBytesPerRow:W*4
            destinationBytesPerImage:W*H*4];
        [blit endEncoding];[copy commit];[copy waitUntilCompleted];
        check(copy.status==MTLCommandBufferStatusCompleted,@"audit readback");
        auto sha=[](const void *p,size_t n)->NSString*{
            unsigned char bytes[CC_SHA256_DIGEST_LENGTH];CC_SHA256(p,CC_LONG(n),bytes);
            return [[NSData dataWithBytes:bytes length:sizeof(bytes)] base64EncodedStringWithOptions:0];
        };
        digest=sha(buf.contents,buf.length);
        NSData *canonical=[NSJSONSerialization dataWithJSONObject:pose options:NSJSONWritingSortedKeys error:&err];
        check(canonical!=nil,@"canonical pose");
        state=sha(canonical.bytes,canonical.length);
        if(auto dir=getenv("ASPECT_RECORD_POSES")){
            NSString *path=join([NSString stringWithUTF8String:dir],[NSString stringWithFormat:@"%06u.json",frame]);
            check([message writeToFile:path atomically:NO encoding:NSUTF8StringEncoding error:&err],@"record pose");
        }
    }
    NSDictionary *stats=@{@"hard":@(e.liveHard),@"owner":@(e.cameraOwner),@"maps":@(e.needsDepth()),@"store":digest,@"state":state,@"simple_draws":@(e.simpleDraws),
        @"load_ms":@((loaded-begin)/1000),@"parse_ms":@((parsed-loaded)/1000),@"core_ms":@((done-parsed)/1000),@"frame":@(frame++),@"width":@(W),@"height":@(H),@"bytes":@0,
        @"gpu_ms":@((cb.GPUEndTime-cb.GPUStartTime)*1000),@"update_ms":@((updated-begin)/1000),
        @"submit_ms":@((submitted-updated)/1000),@"render_ms":@((done-submitted)/1000),
        @"total_ms":@((done-begin)/1000),@"readback_ms":@0,
        @"deformed_vertices":@(e.changedVertices),@"refits":@(e.refits),@"enhanced":@(e.bounce),@"lights":@([pose[@"lights"] count]),
        @"triangles":@(e.submitted),@"draws":@(e.draws),@"metal_bytes":@(e.dev.currentAllocatedSize),
        @"rss_bytes":@(ru.ru_maxrss)};
    return [[NSString alloc]initWithData:[NSJSONSerialization dataWithJSONObject:stats options:0 error:&err] encoding:NSUTF8StringEncoding];
}
