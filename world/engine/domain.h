#pragma once
#include <array>
#include <cstring>
// Compile convex opaque faces per translation group. A patch only answers
// binary finite shadows. Material, alpha, texture and nearest-owner lookups
// keep the original mesh. The packed lower trees are immutable. Refit just
// the tree over object translations before a serial World frame.
struct ApertureDomain {
    using Loop=std::vector<unsigned>;
    struct Node {float4 lo,hi;};
    struct Face {Loop v;float3 lo,hi;unsigned head=0;};
    struct Root {unsigned node,shift,batch;float3 lo,hi;};
    std::vector<Root> roots;
#include "occupied.h"
    unsigned top=0;
    id<MTLComputePipelineState> bounds,cells;
    void buildCells(id<MTLCommandBuffer> cb,const Frame &a,Texture z,id<MTLBuffer> atlas){
        if(!cells)return;
        if(occupied&&!primaryOnly)dirty(atlas,a);
        if(occupied>=45){
            auto n=(Node*)atlas.contents;
            auto p=(float4*)(n+bits(n->hi.w));
            p[0].z=word(1-bits(p[0].z));
            memcpy(p+bits(p[0].w),oldView.data(),sizeof(oldView));
            float3 x=a.right.xyz,y=a.up.xyz,z=a.forward.xyz;
            // Project into the previous screen in group-local coordinates.
            // Only a lookup hint. A hit must still satisfy both inclusions.
            oldView={v4(a.eye.xyz-p[bits(p[0].y)].xyz),v4(cross(y,z)),v4(cross(z,x)),v4(cross(x,y))};
        }
        if(!a.lightCount)return;
        auto e=[cb computeCommandEncoder];
        [e setComputePipelineState:bounds];
        [e setBytes:&a length:sizeof(a) atIndex:0];
        [e setBuffer:atlas offset:0 atIndex:1];
        [e setTexture:z atIndex:0];
        [e dispatchThreadgroups:MTLSizeMake(slots(),1,1) threadsPerThreadgroup:MTLSizeMake(32,1,1)];
        [e memoryBarrierWithScope:MTLBarrierScopeBuffers];
        [e setComputePipelineState:cells];
        [e dispatchThreads:MTLSizeMake(slots(),a.lightCount,1) threadsPerThreadgroup:MTLSizeMake(64,1,1)];
        [e endEncoding];
    }
    static float word(unsigned x){float f;memcpy(&f,&x,4);return f;}
    static unsigned bits(float x){unsigned i;memcpy(&i,&x,4);return i;}
    static constexpr unsigned object=0x80000000u;
    static bool joinFace(Loop &a,const Loop &b,int i,int j,const std::vector<float3>&p){
        Loop c;
        for(unsigned k=1;k<a.size();k++)c.push_back(a[(i+k)%a.size()]);
        for(unsigned k=1;k<b.size();k++)c.push_back(b[(j+k)%b.size()]);
        auto at=[&](int k)->double3{auto v=p[c[(k+c.size())%c.size()]];return {v.x,v.y,v.z};};
        // Require coplanarity to roundoff in double. Keep uncertain edges.
        double3 n={};
        for(int k=0;k<(int)c.size();k++){
            double3 d=cross(at(k)-at(k-1),at(k+1)-at(k));
            if(length_squared(d)>length_squared(n))n=d;
        }
        if(!(length_squared(n)>0))return false;
        for(int k=0;k<(int)c.size();k++){
            double3 d=at(k)-at(0);
            if(fabs(dot(d,n))>1e-14*length(d)*length(n))return false;
        }
        for(int k=int(c.size())-1;k>=0;k--){
            if(c.size()<3)return false;
            auto u=at(k)-at(k-1),v=at(k+1)-at(k);
            if(length_squared(cross(u,v))==0&&dot(u,v)>0)c.erase(c.begin()+k);
        }
        if(c.size()<3||c.size()>8)return false;
        for(int k=0;k<(int)c.size();k++){
            auto e=cross(n,at(k+1)-at(k));
            for(int l=0;l<(int)c.size();l++)
                if(l!=k&&l!=(k+1)%int(c.size())&&!(dot(e,at(l)-at(k))>0))return false;
        }
        a.swap(c);return true;
    }
// policy begin
    bool propose=false;
// policy end
    bool cores=false;
    std::vector<unsigned> links;
    void weld(std::vector<Face>&faces,const std::vector<float3>&p){
        struct Side {unsigned a,b,f,k;bool operator<(const Side&x)const{
            return a==x.a?b<x.b:a<x.a;
        }};
        for(int pass=0;pass<8;pass++){
            std::vector<Side>s;s.reserve(faces.size()*3);
            for(unsigned f=0;f<faces.size();f++){
                auto &v=faces[f].v;
                for(unsigned k=0;k<v.size();k++){
                    unsigned a=v[k],b=v[(k+1)%v.size()];
                    s.push_back({std::min(a,b),std::max(a,b),f,k});
                }
            }
            std::sort(s.begin(),s.end());
            std::vector<bool> used(faces.size());bool any=false;
            for(size_t i=1;i<s.size();i++){
                auto x=s[i-1],y=s[i];
                if(x<y||x.f==y.f||used[x.f]||used[y.f])continue;
                auto &a=faces[x.f],&b=faces[y.f];
                if(a.v[x.k]==b.v[y.k])continue;
                if(joinFace(a.v,b.v,x.k,y.k,p)){
                    if(cores)links[b.head]=a.head;
                    a.lo=min(a.lo,b.lo);a.hi=max(a.hi,b.hi);b.v.clear();
                    used[x.f]=used[y.f]=true;any=true;
                }
            }
            if(!any)break;
            faces.erase(std::remove_if(faces.begin(),faces.end(),[](auto &f){return f.v.empty();}),faces.end());
        }
    }
    // Stackless preorder. lo.w is the first node after this subtree.
    // hi.w selects an object shift, a face, or zero for internal.
    template<class Leaf> static void tree(std::vector<Node>&nodes,Face *f,unsigned n,Leaf &leaf){
        float3 l=f->lo,h=f->hi;
        for(unsigned i=1;i<n;i++){l=min(l,f[i].lo);h=max(h,f[i].hi);}
        unsigned id=nodes.size(),ptr=0;
        nodes.push_back({v4(l),v4(h)});
        if(n==1)ptr=leaf(id,*f);
        else{
            float3 e=h-l;int k=e.x>=std::max(e.y,e.z)?0:e.y>=e.z?1:2;
            std::nth_element(f,f+n/2,f+n,[k](auto &a,auto &b){return a.lo[k]+a.hi[k]<b.lo[k]+b.hi[k];});
            tree(nodes,f,n/2,leaf);tree(nodes,f+n/2,n-n/2,leaf);
        }
        nodes[id].lo.w=word(nodes.size());nodes[id].hi.w=word(ptr);
    }
#include "contour.h"
    void compile(id<MTLDevice> dev,id<MTLBuffer> __strong &atlas,const std::vector<Batch>&b,
                 const float *xyz,const unsigned *ix,bool merge,int lights){
        double begin=us();
        std::map<int,std::vector<unsigned>> objects;
        for(unsigned i=0;i<b.size();i++)if(b[i].rayVisible()&&b[i].count)objects[b[i].obj].push_back(i);
        std::vector<Node> nodes(1);
        std::vector<float4> data(1);
        std::vector<Face> groups;
        unsigned original=0,patches=0,sides=0;
        if(cores){
            unsigned n=0;
            for(auto &v:b)if(v.rayVisible()){
                check(v.first%3==0,@"contour core needs aligned triangle spans");
                n=std::max(n,unsigned(v.first+v.count)/3);
            }
            links.assign(n,~0u);
        }
        for(auto &entry:objects){
            std::vector<float3> p;
            std::map<std::array<float,3>,unsigned> keys;
            std::vector<Face> faces;
            for(auto bi:entry.second){
                auto &batch=b[bi];
                for(int j=0;j<batch.count;j+=3){
                    Face f={{},float3{}+INFINITY,float3{}-INFINITY};
                    for(int k=0;k<3;k++){
                        auto a=xyz+8ull*ix[batch.first+j+k];
                        auto h=keys.emplace(std::array<float,3>{a[0],a[1],a[2]},p.size());
                        if(h.second)p.push_back(float3{a[0],a[1],a[2]});
                        auto id=h.first->second;
                        f.lo=min(f.lo,p[id]);f.hi=max(f.hi,p[id]);f.v.push_back(id);
                    }
                    if(cores){
                        f.head=(batch.first+j)/3;
                        check(links[f.head]==~0u,@"contour core needs disjoint triangle spans");
                        links[f.head]=f.head;
                    }
                    faces.push_back(std::move(f));
                }
            }
            original+=faces.size();if(merge)weld(faces,p);patches+=faces.size();
            auto leaf=[&](unsigned,Face &f)->unsigned{
                unsigned addr=data.size();
                if(cores)links[f.head]=object|addr;
                for(auto i:f.v)data.push_back(v4(p[i]));
                data[addr].w=word(f.v.size());sides+=f.v.size();return addr;
            };
            unsigned start=nodes.size();
            tree(nodes,faces.data(),faces.size(),leaf);
            if(contours)contourTree(nodes,data,start);
            groups.push_back({{start,entry.second.front()},nodes[start].lo.xyz,nodes[start].hi.xyz});
        }
        check(!groups.empty(),@"empty aperture domain");
        top=nodes.size();
        auto root=[&](unsigned id,Face &f)->unsigned{
            roots.push_back({id,f.v[0],f.v[1],f.lo,f.hi});
            return object|f.v[0];
        };
        tree(nodes,groups.data(),groups.size(),root);
        // One shift per motion group. Its w is the immutable subtree root.
        for(auto &r:roots){
            nodes[r.node].hi.w=word(object|unsigned(data.size()));
            data.push_back(float4{0,0,0,word(r.shift)});
            r.shift=data.size()-1;
        }
        if(cores){
            unsigned start=data.size();
            data[0].x=word(start);
            data.resize(start+(links.size()+3)/4);
            for(unsigned i=0;i<links.size();i++){
                unsigned j=links[i];
                if(j==~0u)continue;
                while(!(j&object))j=links[j];
                data[start+i/4][i%4]=word(j&~object);
            }
            std::vector<unsigned>().swap(links);
        }
        if(occupied&&!primaryOnly)charts(nodes,data,b,xyz,ix);
        if(occupied>=45){
            data[0].w=word(data.size());
            data.resize(data.size()+4);
        }
        size_t bytes=nodes.size()*sizeof(Node)+data.size()*sizeof(float4);
        nodes[0].lo.x=word(bytes/16);
// policy begin
        if(propose)bytes+=size_t(slots())*16*lights;
// policy end
        if(lights)bytes+=size_t(slots())*(32+192*lights);
        if(occupied>=44){
            unsigned best=0;
            for(auto &root:roots){
                unsigned i=bits(data[root.shift].w),size=bits(nodes[i].lo.w)-i;
                if(size>best){best=size;data[0].y=word(root.shift);}
            }
            check(occupied==44||bytes/16<UINT32_MAX,@"local law offset");
            data[0].x=word(bytes/16);
            if(occupied>=45)bytes+=size_t(slots())*lights*2*(48+192);
        }
        check(bytes<object,@"domain address limit");
        nodes[0].lo.w=word(top);nodes[0].hi.w=word(nodes.size());
        atlas=[dev newBufferWithLength:bytes options:MTLResourceStorageModeShared];
        check(atlas!=nil,@"domain allocation");
        auto dst=(Node*)atlas.contents;
        if(occupied>=45){
            size_t offset=16ull*bits(data[0].x);
            memset((char*)dst+offset,0,bytes-offset);
        }
        memcpy(dst,nodes.data(),nodes.size()*sizeof(Node));
        memcpy(dst+nodes.size(),data.data(),data.size()*sizeof(float4));
        if(contours)printf("contour_blocks=%u contour_pairs=%u\n",blocks,paired);
        printf("domain_compile_us=%.3f triangles=%u patches=%u sides=%u roots=%zu nodes=%zu bytes=%zu\n",
            us()-begin,original,patches,sides,roots.size(),nodes.size(),bytes);
    }
    void bind(id<MTLBuffer> atlas,const std::vector<Batch>&b){
        auto n=(Node*)atlas.contents;
        unsigned end=bits(n[0].hi.w);
        auto d=(float4*)(n+end);
        for(auto &r:roots){
            float3 shift=b[r.batch].d.offset.xyz;
            d[r.shift].xyz=shift;
            n[r.node].lo.xyz=r.lo+shift;n[r.node].hi.xyz=r.hi+shift;
        }
        for(unsigned i=end;i-->top;)if(!bits(n[i].hi.w)){
            auto &l=n[i+1],&r=n[bits(l.lo.w)];
            n[i].lo.xyz=min(l.lo.xyz,r.lo.xyz);n[i].hi.xyz=max(l.hi.xyz,r.hi.xyz);
        }
    }
};
