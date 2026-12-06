// Live linear blend deformation. Static views and all optical rays consume the
// same current vertex buffer. The source ranges of animated surfaces are private.
#include "aspect_skin.h"
using Influence = aspect::skin::Influence;
struct Palette {
    std::vector<float4x4> matrices;
    id<MTLBuffer> gpu;
    bool changed=false;
    void update(id<MTLDevice> dev,NSArray *rows){
        check([rows isKindOfClass:NSArray.class]&&rows.count&&rows.count<=65536,@"invalid joint palette");
        changed=matrices.size()!=rows.count;
        matrices.resize(rows.count);
        for(unsigned i=0;i<rows.count;i++){
            NSArray *r=rows[i];
            check([r isKindOfClass:NSArray.class]&&r.count==3,@"invalid joint transform");
            auto m=transpose(float4x4{vec(r[0],4),vec(r[1],4),vec(r[2],4),float4{0,0,0,1}});
            if(changed||memcmp(&m,&matrices[i],sizeof(m))!=0){matrices[i]=m;changed=true;}
        }
        auto bytes=sizeof(float4x4)*matrices.size();
        if(!gpu||gpu.length<bytes)gpu=[dev newBufferWithLength:bytes options:MTLResourceStorageModeShared];
        check(gpu!=nil,@"joint palette allocation");
        if(changed)memcpy(gpu.contents,matrices.data(),bytes);
    }
};
struct Skin {
    unsigned start=0,count=0;
    int object=0;
    bool dirty=false,initialized=false;
    aspect::skin::Support support;
    id<MTLBuffer> rest,weights;
    void init(id<MTLDevice> dev,NSDictionary *d,NSData *v,NSData *w,const uint32_t *indices){
        start=integer(d[@"vertex_start"]);count=integer(d[@"vertex_count"]);object=integer(d[@"object"]);
        size_t offset=integer(d[@"skin_offset"]);
        check(count&&size_t(start)+count<=v.length/32&&offset+count<=w.length/sizeof(Influence),@"skin range");
        for(int j=0,n=integer(d[@"count"]);j<n;j++)
            check(indices[j]>=start&&indices[j]-start<count,@"skinned draw references foreign vertex");
        auto p=static_cast<const float*>(v.bytes)+8ull*start;
        auto src=static_cast<const Influence*>(w.bytes)+offset;
        for(unsigned i=0;i<count;i++){
            check(support.add({p[i*8],p[i*8+1],p[i*8+2]},src[i]),@"invalid skin weights or position");
        }
        rest=[dev newBufferWithBytes:p length:32ull*count options:MTLResourceStorageModeShared];
        weights=[dev newBufferWithBytes:src length:sizeof(Influence)*count options:MTLResourceStorageModeShared];
        check(rest&&weights,@"skin allocation");
    }
    aspect::skin::Box update(const Palette &palette){
        dirty=!initialized||palette.changed;
        initialized=true;
        aspect::skin::Box out;
        bool valid=support.bounds(palette.matrices.size(),[&](unsigned joint){
            aspect::skin::Matrix m;
            static_assert(sizeof(m)==sizeof(float4x4));
            memcpy(m.data(),&palette.matrices[joint],sizeof(m));
            return m;
        },out);
        check(valid,@"invalid skin bounds or missing weighted joint");
        return out;
    }
};
