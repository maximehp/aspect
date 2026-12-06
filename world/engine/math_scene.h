#pragma once
#include "chart.h"

// A substituted batch addresses the original vertex buffer. Its representative
// draw supplies the common translation and constant opaque depth policy.
struct ChartRange {
    bool skip=false;
    int first=0,count=0;
    float3 lo=INFINITY+float3{},hi=-INFINITY+float3{};
    std::vector<Chunk> chunks;
};
struct ChartPlan {
    int effort=0;bool mergeOnly=false;
    double tolerance=0,buildMs=0,bound=0;
    id<MTLBuffer> indices=nil;
    std::vector<ChartRange> ranges;
    unsigned input=0,output=0,residual=0,groups=0,merged=0,fallback=0,knots=0,candidates=0,rejected=0;
    unsigned long long submitted=0,draws=0;
    void build(id<MTLDevice> dev,const std::vector<Batch>& batches,const std::vector<Material>& materials,
               const float* xyz,const uint32_t* ids,bool eligible){
        double start=us();
        std::map<int,std::vector<unsigned>> sets;
        ranges.resize(batches.size());
        for(unsigned i=0;i<batches.size();i++){
            auto &b=batches[i];input+=b.count/3;
            if(eligible&&!b.blend&&!b.skinned&&materials[b.mat].d.mrc.z<0)
                sets[effort==1?int(i):b.obj].push_back(i);
        }
        output=residual=input;fallback=unsigned(batches.size());
        std::vector<uint32_t> stream;
        for(auto &entry:sets){
            auto &group=entry.second;
            chart::Mesh mesh;
            for(auto i:group){
                auto &b=batches[i];
                for(int j=0;j<b.count;j+=3){
                    chart::Face f{};
                    for(int k=0;k<3;k++){
                        auto idn=ids[b.first+j+k];auto p=xyz+8ull*idn;
                        f.v[k]=mesh.add({p[0],p[1],p[2]},idn);
                    }
                    mesh.faces.push_back(f);
                }
            }
            unsigned before=unsigned(mesh.faces.size());candidates++;
            if(!mergeOnly)mesh.simplify(effort,tolerance);
            unsigned after=unsigned(mesh.faces.size());
            // Estimate projection work with a modest command setup allowance.
            // Require a 5% saving to pay for extra indexing and changed culling.
            // This proxy is deliberately independent of camera or authored IDs.
            if(100.*(after+256)>95.*(before+256.*group.size())){rejected++;continue;}
            check(stream.size()+3ull*after<=INT_MAX,@"compiled index capacity");
            groups++;merged+=unsigned(group.size()-1);fallback-=unsigned(group.size());
            knots+=(before-after)/2;output-=before-after;residual-=before;
            for(auto i:group)ranges[i].skip=true;
            auto &r=ranges[group.front()];r.skip=false;r.first=int(stream.size());
            for(auto &f:mesh.faces){
                bound=std::max(bound,f.error);residual+=f.residual;
                if(r.count%3072==0)r.chunks.push_back({int(stream.size()),0,INFINITY+float3{},-INFINITY+float3{}});
                auto &c=r.chunks.back();
                for(auto idn:f.v){
                    auto p=mesh.points[idn];float3 pt={p[0],p[1],p[2]};
                    r.lo=min(r.lo,pt);r.hi=max(r.hi,pt);
                    c.lo=min(c.lo,pt);c.hi=max(c.hi,pt);c.count++;r.count++;
                    stream.push_back(mesh.source[idn]);
                }
            }
        }
        if(!stream.empty()){
            indices=[dev newBufferWithBytes:stream.data() length:stream.size()*4 options:MTLResourceStorageModeShared];
            check(indices!=nil,@"compiled index allocation");
        }else std::vector<ChartRange>().swap(ranges);
        buildMs=(us()-start)*.001;
    }
    void report(NSString *out){
        printf("submitted_map_triangles=%llu map_draws=%llu\n",submitted,draws);
        if(!effort)return;
        size_t bytes=sizeof(*this)+ranges.capacity()*sizeof(ChartRange)+indices.allocatedSize;
        for(auto &r:ranges)bytes+=r.chunks.capacity()*sizeof(Chunk);
        NSDictionary *m=@{@"effort":@(effort),@"merge_only":@(mergeOnly),@"tolerance":@(tolerance),@"max_bound":@(bound),
            @"build_ms":@(buildMs),@"retained_bytes":@(bytes),@"gpu_index_bytes":@(indices.allocatedSize),
            @"input_triangles":@(input),@"output_triangles":@(output),@"fallback_triangles":@(residual),
            @"update_ms":@0,@"groups":@(groups),@"candidate_groups":@(candidates),@"rejected_groups":@(rejected),
            @"removed_knots":@(knots),@"merged_draws":@(merged),@"fallback_draws":@(fallback),
            @"submitted_map_triangles":@(submitted),@"map_draws":@(draws)};
        NSData *data=[NSJSONSerialization dataWithJSONObject:m options:0 error:nil];
        check([data writeToFile:join(out,@"math.json") atomically:YES],@"compiler metrics");
    }
};
