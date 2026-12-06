#pragma once
#include "domain.h"
// Slot 14 binds a depth envelope or the spherical candidate lists. The audit separately traces every
// segment and counts disagreements, so audit timings are never competitive.
struct BeamPlan {
    ApertureDomain domain;
    static constexpr int apertureSide=32, apertureLimit=48, counterCount=45;
    bool aperture=false,serialAperture=false;
    void apertureFrame(id<MTLCommandBuffer> cb,const Frame &a,const std::vector<Batch> &batches,
                       id<MTLBuffer> v,id<MTLBuffer> ix){
        if(domain.top)return;
        if(!a.lightCount)return;
        auto clear=[cb blitCommandEncoder];
        [clear fillBuffer:atlas range:NSMakeRange(0,4ull*6*a.lightCount*apertureSide*apertureSide) value:0];
        [clear endEncoding];
        auto e=[cb computeCommandEncoder];e.label=@"Finite aperture candidates";
        [e setComputePipelineState:build];
        [e setBytes:&a length:sizeof(a) atIndex:0];
        [e setBuffer:v offset:0 atIndex:1];[e setBuffer:atlas offset:0 atIndex:5];
        unsigned base=0;
        for(auto &b:batches)if(b.rayVisible()&&b.count){
            float4 p=b.d.offset;p.w=b.d.mrc.z<0;
            [e setBuffer:ix offset:4ull*b.first atIndex:2];
            [e setBytes:&p length:sizeof(p) atIndex:3];
            [e setBytes:&base length:4 atIndex:4];
            unsigned width=serialAperture?1:32;
            [e dispatchThreads:MTLSizeMake(width,b.count/3,a.lightCount) threadsPerThreadgroup:MTLSizeMake(width,64/width,1)];
            base+=b.count/3;
        }
        [e endEncoding];rebuilds++;
    }
    int side=-1;bool audit=false,scalar=false,witness=false,residual=false;
    id<MTLBuffer> atlas,counts;
    id<MTLComputePipelineState> build;
    unsigned long long total[counterCount]={};
    // Flat packets have immutable triangle buffers and coverage classes.
    // Retain only the last successful geometry/light key. Do not hash poses.
    std::vector<float4> key;
    unsigned rebuilds=0;
    void encode(id<MTLCommandBuffer> cb,const Frame &a,const std::vector<Batch>& batches,
                id<MTLBuffer> vertices,id<MTLBuffer> indices,const Visibility &rays,const Hits &hits){
        if(aperture){apertureFrame(cb,a,batches,vertices,indices);return;}
        if(side<=0)return;
        bool dirty=key.size()!=batches.size()+a.lightCount;
        key.resize(batches.size()+a.lightCount);
        auto visit=[&](size_t i,float4 p){
            dirty|=memcmp(&key[i],&p,sizeof(p))!=0;key[i]=p;
        };
        for(int j=0;j<a.lightCount;j++)visit(j,a.light[j]);
        for(size_t j=0;j<batches.size();j++){
            auto &b=batches[j];float4 p=b.d.offset;
            p.w=b.rayVisible()?(b.d.mrc.z<0?1.f:2.f):0.f;
            visit(a.lightCount+j,p);
        }
        if(!dirty)return;
        rebuilds++;
        if(witness){
            auto e=[cb computeCommandEncoder];e.label=@"Opaque beam witnesses";
            [e setComputePipelineState:build];
            [e setBytes:&a length:sizeof(a) atIndex:0];
            [e setBuffer:vertices offset:0 atIndex:1];[e setBuffer:indices offset:0 atIndex:2];
            [e setAccelerationStructure:rays.top atBufferIndex:3];
            for(id<MTLAccelerationStructure> tree in rays.groups)[e useResource:tree usage:MTLResourceUsageRead];
            [e setBuffer:atlas offset:0 atIndex:4];
            [e setBuffer:hits.starts offset:0 atIndex:5];[e setBuffer:hits.records offset:0 atIndex:6];
            [e dispatchThreads:MTLSizeMake(side,side,6*a.lightCount) threadsPerThreadgroup:MTLSizeMake(8,8,1)];
            [e endEncoding];
            return;
        }
        auto clear=[cb blitCommandEncoder];
        [clear fillBuffer:atlas range:NSMakeRange(0,atlas.length) value:0];[clear endEncoding];
        auto e=[cb computeCommandEncoder];e.label=@"Light beam bounds";
        [e setComputePipelineState:build];
        [e setBytes:&a length:sizeof(a) atIndex:0];[e setBuffer:vertices offset:0 atIndex:1];
        [e setBuffer:atlas offset:0 atIndex:4];
        for(auto &b:batches)if(b.rayVisible()&&b.count){
            float4 p=b.d.offset;p.w=b.d.mrc.z<0;
            [e setBytes:&p length:sizeof(p) atIndex:3];
            [e setBuffer:indices offset:4ull*b.first atIndex:2];
            unsigned n=b.count/3;
            [e setBytes:&n length:sizeof(n) atIndex:5];
            [e dispatchThreadgroups:MTLSizeMake((n+127)/128,a.lightCount,1) threadsPerThreadgroup:MTLSizeMake(128,1,1)];
        }
        [e endEncoding];
    }
    // Diagnostic only. Camera timing and batch timing run in separate processes.
    bool batch=false,single=false;
    id<MTLComputePipelineState> endpoints,query;
    id<MTLBuffer> points,results,sizes;
    void measure(id<MTLCommandQueue> queue,const Frame &a,const std::vector<Batch>& batches,
                 id<MTLBuffer> v,id<MTLBuffer> ix,const Visibility &rays,const Hits &hits){
        constexpr unsigned N=1<<20;
        unsigned n=hits.order.size();
        if(!points){
            std::vector<unsigned> counts;
            for(int j:hits.order){
                check(batches[j].count>=3,@"batch needs nonempty triangle groups");
                counts.push_back(batches[j].count/3);
            }
            sizes=[queue.device newBufferWithBytes:counts.data() length:4*n options:MTLResourceStorageModeShared];
            points=[queue.device newBufferWithLength:16*N options:MTLResourceStorageModePrivate];
            results=[queue.device newBufferWithLength:4*N options:MTLResourceStorageModeShared];
            check(points&&results&&sizes,@"beam batch buffers");
        }
        for(int pass=-1;pass<2;pass++){
            auto cb=[queue commandBuffer];auto e=[cb computeCommandEncoder];
            [e setComputePipelineState:(pass<0?endpoints:query)];
            [e setBytes:&a length:sizeof(a) atIndex:0];
            [e setBuffer:v offset:0 atIndex:1];[e setBuffer:ix offset:0 atIndex:2];
            if(pass<0){
                [e setBuffer:hits.records offset:0 atIndex:3];
                [e setBuffer:sizes offset:0 atIndex:4];[e setBytes:&n length:4 atIndex:5];
                [e setBuffer:points offset:0 atIndex:6];
            }else{
                [e setAccelerationStructure:rays.top atBufferIndex:3];
                for(id<MTLAccelerationStructure> t in rays.groups)[e useResource:t usage:MTLResourceUsageRead];
                for(Texture t in hits.textures)[e useResource:t usage:MTLResourceUsageRead];
                [e setBuffer:atlas offset:0 atIndex:4];[e setBuffer:hits.starts offset:0 atIndex:5];
                [e setBuffer:hits.records offset:0 atIndex:6];[e setBuffer:points offset:0 atIndex:7];
                [e setBuffer:results offset:0 atIndex:8];[e setBytes:&pass length:4 atIndex:9];
            }
            [e dispatchThreads:MTLSizeMake(N,1,1) threadsPerThreadgroup:MTLSizeMake(128,1,1)];
            [e endEncoding];[cb commit];[cb waitUntilCompleted];
            check(cb.status==MTLCommandBufferStatusCompleted,cb.error.description?:@"beam batch");
            if(pass>=0){
                auto p=static_cast<uint32_t*>(results.contents);
                uint64_t hash=14695981039346656037ull;
                for(unsigned i=0;i<N;i++)hash=(hash^p[i])*1099511628211ull;
                printf("batch=%d hash=%llu ms=%.6f\n",pass,(unsigned long long)hash,1000*(cb.GPUEndTime-cb.GPUStartTime));
            }
        }
    }
    void collect(){
        if(!audit)return;
        auto p=static_cast<uint32_t*>(counts.contents);
        for(int i=0;i<counterCount;i++){total[i]+=p[i];p[i]=0;}
    }
    void report(){
        if(side<0)return;
        printf("beam_side=%d beam_bytes=%lu key_bytes=%zu rebuilds=%u",side,atlas.length,key.capacity()*sizeof(float4),rebuilds);
        for(int i=0;i<(aperture?counterCount:24);i++)printf(" b%d=%llu",i,total[i]);
        puts("");
    }
};
