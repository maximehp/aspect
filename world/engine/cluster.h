// Optional spatial partition. Only triangle order inside a material draw changes.
// Equal-depth winners can therefore differ. Compare stored bytes separately.
struct Tri { uint32_t i[3];float3 c; };
static void split(Tri *begin,Tri *end){
    if(end-begin<=512)return;
    float3 lo=begin->c,hi=lo;
    for(auto t=begin+1;t!=end;t++){lo=min(lo,t->c);hi=max(hi,t->c);}
    float3 h=hi-lo;
    int k=h.x>=h.y&&h.x>=h.z?0:h.y>=h.z?1:2;
    auto mid=begin+512*((end-begin+511)/1024);
    std::nth_element(begin,mid,end,[k](const Tri &a,const Tri &b){return a.c[k]<b.c[k];});
    split(begin,mid);split(mid,end);
}
static id<MTLBuffer> clustered(id<MTLDevice> dev,const float *xyz,const uint32_t *ids,std::vector<Batch>& batches){
    auto pt=[&](uint32_t i){auto p=xyz+8ull*i;return float3{p[0],p[1],p[2]};};
    std::vector<uint32_t> sorted;
    for(auto &b:batches){
        std::vector<Tri> tris(b.count/3);
        for(size_t j=0;j<tris.size();j++){
            auto &t=tris[j];memcpy(t.i,ids+b.first+3*j,sizeof(t.i));
            t.c=(pt(t.i[0])+pt(t.i[1])+pt(t.i[2]))/3.f;
        }
        split(tris.data(),tris.data()+tris.size());
        check(sorted.size()+b.count<=INT_MAX,@"cluster index capacity");
        b.first=int(sorted.size());b.chunks.clear();
        for(auto &t:tris){
            if((sorted.size()-b.first)%1536==0)b.chunks.push_back({int(sorted.size()),0,INFINITY+float3{},-INFINITY+float3{}});
            auto &c=b.chunks.back();
            for(auto i:t.i){sorted.push_back(i);c.count++;c.lo=min(c.lo,pt(i));c.hi=max(c.hi,pt(i));}
        }
    }
    return [dev newBufferWithBytes:sorted.data() length:sorted.size()*4 options:MTLResourceStorageModeShared];
}
