// Preserve the compact flat shader ABI. The common prefix is copied by value.
struct FlatDraw {float4 offset,base,mrc,emission,optics;};
static_assert(sizeof(FlatDraw)==offsetof(Draw,placement));
template<class D> struct HitRecord {
    D d;
    uint32_t first,pad;
    MTLResourceID base,mr,em,normal;
};
static_assert(sizeof(HitRecord<Draw>)==288&&sizeof(HitRecord<FlatDraw>)==128);
struct Hits {
    id<MTLBuffer> starts,records;
    bool placed=false;
    std::vector<int> order;
    NSArray *textures;
    Texture result[6];
    id<MTLComputePipelineState> gather;
    void init(id<MTLDevice> dev,const std::vector<std::vector<int>>& instances,NSArray *maps,Texture white){
        check(dev.argumentBuffersSupport==MTLArgumentBuffersTier2&&dev.supportsRaytracingFromRender,@"Metal 3 tier 2 arguments and render rays required");
        textures=[maps arrayByAddingObject:white];
        std::vector<uint32_t> offsets;
        for(auto &group:instances){
            offsets.push_back(uint32_t(order.size()));
            order.insert(order.end(),group.begin(),group.end());
        }
        starts=[dev newBufferWithBytes:offsets.data() length:offsets.size()*4 options:MTLResourceStorageModeShared];
        records=[dev newBufferWithLength:order.size()*(placed?sizeof(HitRecord<Draw>):sizeof(HitRecord<FlatDraw>)) options:MTLResourceStorageModeShared];
        check(starts&&records,@"hit buffers");
    }
    template<class D> void write(const std::vector<Batch>& batches,const std::vector<Material>& materials){
        auto dst=(HitRecord<D>*)records.contents;
        for(size_t i=0;i<order.size();i++){
            auto &b=batches[order[i]];auto &m=materials[b.mat];
            D draw;
            memcpy(&draw,&b.d,sizeof(draw));
            dst[i]={draw,uint32_t(b.first),0,m.t.gpuResourceID,m.m.gpuResourceID,m.e.gpuResourceID,m.n.gpuResourceID};
        }
    }
    void update(const std::vector<Batch>& batches,const std::vector<Material>& materials){
        if(placed)write<Draw>(batches,materials);
        else write<FlatDraw>(batches,materials);
    }
};
