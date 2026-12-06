// A second hierarchy may erase internal opaque boundaries only for binary
// queries. Keep the original geometry and material bindings for landings.
struct ShadowMesh {
    int mode=0; // 1 groups by translation, 2 also removes planar knots, 3 specializes without a second tree
    Visibility tree;
    void init(id<MTLDevice> dev,id<MTLCommandQueue> queue,id<MTLBuffer> vertices,
              id<MTLBuffer> indices,const std::vector<std::vector<int>>& placements,
              const std::vector<Batch>& source){
        double begin=us();
        auto xyz=static_cast<const float*>(vertices.contents);
        auto ix=static_cast<const uint32_t*>(indices.contents);
        std::vector<uint32_t> out;
        std::vector<Batch> spans;
        std::vector<std::vector<int>> groups;
        size_t before=0;
        for(auto &group:placements){
            chart::Mesh mesh;
            Batch b{};
            b.first=int(out.size());
            for(int i:group){
                auto &src=source[i];
                check(!src.skinned&&!src.blend&&!src.turn&&src.d.mrc.z<0,@"shadow compilation requires opaque rigid triangles; omit --shadow-charts/--shadow-group for native mask traversal");
                before+=src.count/3;
                if(mode==1){
                    out.insert(out.end(),ix+src.first,ix+src.first+src.count);
                    continue;
                }
                for(int j=0;j<src.count;j+=3){
                    chart::Face f{};
                    for(int k=0;k<3;k++){
                        uint32_t v=ix[src.first+j+k];
                        auto p=xyz+8ull*v;
                        f.v[k]=mesh.add({p[0],p[1],p[2]},v);
                    }
                    mesh.faces.push_back(f);
                }
            }
            if(mode==2)mesh.simplify(2,0);
            check(out.size()+3ull*mesh.faces.size()<=INT_MAX,@"binary index capacity");
            for(auto &f:mesh.faces){
                check(f.error==0,@"binary substitution requires zero geometric error");
                for(auto i:f.v)out.push_back(mesh.source[i]);
            }
            b.count=int(out.size())-b.first;
            groups.push_back({int(spans.size())});
            spans.push_back(b);
        }
        auto compiled=[dev newBufferWithBytes:out.data() length:4*out.size() options:MTLResourceStorageModeShared];
        check(compiled!=nil,@"binary index allocation");
        double ready=us();
        tree.init(dev,queue,vertices,compiled,groups,spans);
        // Bottom builds have completed. Future top updates read the original
        // group's single rigid transform. No compiled index buffer is retained.
        for(size_t i=0;i<placements.size();i++)tree.first[i]=placements[i].front();
        printf("binary_mode=%d before=%zu after=%zu groups=%zu compile_ms=%.5f build_ms=%.5f\n",
               mode,before,out.size()/3,groups.size(),(ready-begin)/1000,(us()-ready)/1000);
    }
};
