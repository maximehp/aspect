// Rigid bottom levels share local geometry. Animated levels refit only on
// changed palettes. The instance hierarchy carries live placements.
struct Visibility {
    NSMutableArray<id<MTLAccelerationStructure>> *groups=[NSMutableArray array];
    MTLInstanceAccelerationStructureDescriptor *desc=[MTLInstanceAccelerationStructureDescriptor descriptor];
    id<MTLAccelerationStructure> top;
    id<MTLBuffer> scratch,instances;
    std::vector<unsigned> prototype,first;
    struct Dynamic {
        unsigned batch,tree;
        MTLPrimitiveAccelerationStructureDescriptor *desc;
        id<MTLBuffer> scratch;
    };
    std::vector<Dynamic> dynamic;
    void init(id<MTLDevice> dev,id<MTLCommandQueue> queue,id<MTLBuffer> v,id<MTLBuffer> ix,
              const std::vector<std::vector<int>>& placements,const std::vector<Batch>& batches,bool turnLeaves=false,bool mixed=false){
        mixedOpacity=mixed;
        check(dev.supportsRaytracing,@"--visible requires hardware/API ray support");
        auto cb=[queue commandBuffer];
        auto enc=[cb accelerationStructureCommandEncoder];
        // Key by ordered index spans. Materials and translations are per placement.
        std::map<std::vector<std::pair<int,int>>,unsigned> built;
        uint64_t triangles=0,maskedTriangles=0;
        for(auto &placement:placements){
            std::vector<std::pair<int,int>> key;
            for(int j:placement)key.emplace_back(batches[j].first,
                mixed&&batches[j].d.mrc.z>=0?-batches[j].count:batches[j].count);
            auto entry=built.emplace(key,unsigned(groups.count));
            first.push_back(placement.front());
            prototype.push_back(entry.first->second);
            if(!entry.second)continue;
            NSMutableArray *geometry=[NSMutableArray array];
            for(int j:placement){
                auto &b=batches[j];
                if(b.turn){
                    auto box=[MTLAccelerationStructureBoundingBoxGeometryDescriptor descriptor];
                    std::vector<float> bounds={b.lo.x,b.lo.y,b.lo.z,b.hi.x,b.hi.y,b.hi.z};
                    if(turnLeaves)bounds=turnBounds(static_cast<const float4*>(v.contents)+(-2-b.turn));
                    box.boundingBoxBuffer=[dev newBufferWithBytes:bounds.data() length:bounds.size()*sizeof(float) options:MTLResourceStorageModeShared];
                    box.boundingBoxStride=6*sizeof(float);box.boundingBoxCount=bounds.size()/6;
                    [geometry addObject:box];
                    continue;
                }
                triangles+=b.count/3;
                auto g=[MTLAccelerationStructureTriangleGeometryDescriptor descriptor];
                g.vertexBuffer=v;g.vertexStride=32;g.vertexFormat=MTLAttributeFormatFloat3;
                g.indexBuffer=ix;g.indexBufferOffset=4ull*b.first;g.indexType=MTLIndexTypeUInt32;
                g.triangleCount=b.count/3;g.opaque=!mixed||b.d.mrc.z<0;
                if(!g.opaque)maskedTriangles+=g.triangleCount;
                [geometry addObject:g];
            }
            auto d=[MTLPrimitiveAccelerationStructureDescriptor descriptor];d.geometryDescriptors=geometry;
            bool animated=batches[placement.front()].skinned;
            if(animated)d.usage=MTLAccelerationStructureUsageRefit;
            auto sz=[dev accelerationStructureSizesWithDescriptor:d];
            if(animated){
                auto tmp=[dev newBufferWithLength:std::max<NSUInteger>(256,sz.refitScratchBufferSize) options:MTLResourceStorageModePrivate];
                check(tmp!=nil,@"skin refit scratch");
                dynamic.push_back({unsigned(placement.front()),unsigned(groups.count),d,tmp});
            }
            auto tree=[dev newAccelerationStructureWithSize:sz.accelerationStructureSize];
            auto temp=[dev newBufferWithLength:std::max<NSUInteger>(256,sz.buildScratchBufferSize) options:MTLResourceStorageModePrivate];
            check(tree&&temp,@"bottom level allocation");
            [enc buildAccelerationStructure:tree descriptor:d scratchBuffer:temp scratchBufferOffset:0];
            [groups addObject:tree];
        }
        [enc endEncoding];[cb commit];[cb waitUntilCompleted];
        check(cb.status==MTLCommandBufferStatusCompleted,cb.error.description?:@"bottom level build");
        printf("prototypes=%lu placements=%zu built_triangles=%llu\n",groups.count,placements.size(),triangles);
        if(mixed)printf("hardware_opaque_triangles=%llu shader_alpha_triangles=%llu\n",triangles-maskedTriangles,maskedTriangles);
        instances=[dev newBufferWithLength:placements.size()*sizeof(MTLAccelerationStructureInstanceDescriptor) options:MTLResourceStorageModeShared];
        desc.instanceCount=placements.size();desc.instancedAccelerationStructures=groups;desc.instanceDescriptorBuffer=instances;
        auto sz=[dev accelerationStructureSizesWithDescriptor:desc];
        top=[dev newAccelerationStructureWithSize:sz.accelerationStructureSize];
        scratch=[dev newBufferWithLength:std::max<NSUInteger>(256,sz.buildScratchBufferSize) options:MTLResourceStorageModePrivate];
        check(top&&scratch&&instances,@"top level allocation");
    }
    bool mixedOpacity=false;
    void build(id<MTLCommandBuffer> cb,const std::vector<Batch>& batches){
        id<MTLAccelerationStructureCommandEncoder> refit=nil;
        for(auto &d:dynamic)if(batches[d.batch].refit){
            if(!refit)refit=[cb accelerationStructureCommandEncoder];
            [refit refitAccelerationStructure:groups[d.tree] descriptor:d.desc destination:nil scratchBuffer:d.scratch scratchBufferOffset:0];
        }
        [refit endEncoding];
        auto dst=(MTLAccelerationStructureInstanceDescriptor*)instances.contents;
        for(unsigned i=0;i<first.size();i++){
            auto &d=batches[first[i]].d;
            auto &m=d.placement.columns;
            auto t=m[3]+d.offset;
            float affine[12]={m[0].x,m[0].y,m[0].z,m[1].x,m[1].y,m[1].z,
                              m[2].x,m[2].y,m[2].z,t.x,t.y,t.z};
            dst[i]={};memcpy(&dst[i].transformationMatrix,affine,sizeof(affine));
            dst[i].mask=batches[first[i]].rayVisible()?255:0;dst[i].accelerationStructureIndex=prototype[i];
            dst[i].options=mixedOpacity?MTLAccelerationStructureInstanceOptionNone:MTLAccelerationStructureInstanceOptionOpaque;
        }
        auto enc=[cb accelerationStructureCommandEncoder];
        [enc buildAccelerationStructure:top descriptor:desc scratchBuffer:scratch scratchBufferOffset:0];
        [enc endEncoding];
    }
};
