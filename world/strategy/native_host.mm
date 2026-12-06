// Independent offscreen Metal application. No World executable or frame
// loop is linked. Import the optical compiler through its small host view.
#import <MetalKit/MetalKit.h>
#include <simd/simd.h>
#include <algorithm>
#include <chrono>
#include <map>
#include <unordered_set>
#include <vector>
#include <sys/resource.h>
using namespace simd;
#include "native_host.h"
using Texture=id<MTLTexture>;
using Buf=id<MTLBuffer>;
using AS=id<MTLAccelerationStructure>;
using CB=id<MTLCommandBuffer>;
using Pipe=id<MTLComputePipelineState>;
using Clock=std::chrono::steady_clock;
static auto start=Clock::now();
static double us(){return std::chrono::duration<double,std::micro>(Clock::now()-start).count();}
static void check(bool ok,NSString *s){if(!ok){fprintf(stderr,"host: %s\n",s.UTF8String);exit(2);}}
static float4 v4(float3 p){return {p.x,p.y,p.z,0};}
struct Batch {int first,count,obj,mat;Surface d;bool rayVisible()const{return true;}};
static double copiedUS=0;static size_t copiedBytes=0;
static void hostCopy(void*dst,const void*src,size_t n){
    double begin=us();memcpy(dst,src,n);copiedUS+=us()-begin;copiedBytes+=n;
}
#include "domain.h"
static NSData* data(NSString *path){auto b=[NSData dataWithContentsOfFile:path options:NSDataReadingMappedIfSafe error:nil];check(b!=nil,path);return b;}
static id json(NSString *path){id j=[NSJSONSerialization JSONObjectWithData:data(path) options:0 error:nil];check(j!=nil,path);return j;}
static float4 vec(NSArray *v){check(v.count>=3,@"vector");return {[v[0] floatValue],[v[1] floatValue],[v[2] floatValue],v.count>3?[v[3] floatValue]:0.f};}
static void finish(CB cb){[cb waitUntilCompleted];check(cb.status==MTLCommandBufferStatusCompleted,cb.error.description);}
static double gpu(CB cb){return 1e6*(cb.GPUEndTime-cb.GPUStartTime);}
static constexpr int W=3840,H=2160;
struct Material {Surface d;Texture tex[3];};
int main(int argc,char **argv){@autoreleasepool{
    check(argc==9,@"root shader mode count audit capture rebuild start");
    NSString *root=@(argv[1]);auto file=[&](NSString *s){return [root stringByAppendingPathComponent:s];};
    int mode=atoi(argv[3]),n=atoi(argv[4]),audit=atoi(argv[5]),capture=atoi(argv[6]),rebuild=atoi(argv[7]),first=atoi(argv[8]);
    auto dev=MTLCreateSystemDefaultDevice();check(dev.supportsRaytracing,@"MetalRT");
    auto queue=[dev newCommandQueue];NSError *error=nil;
    auto buf=[&](size_t bytes,MTLResourceOptions flags=MTLResourceStorageModeShared){
        Buf b=[dev newBufferWithLength:bytes options:flags];check(b!=nil,@"buffer");return b;};
    auto image=[&](MTLPixelFormat f,MTLTextureUsage usage){
        auto t=[MTLTextureDescriptor texture2DDescriptorWithPixelFormat:f width:W height:H mipmapped:NO];
        t.storageMode=MTLStorageModePrivate;t.usage=usage;
        Texture b=[dev newTextureWithDescriptor:t];check(b!=nil,@"image");return b;};
    auto options=[MTLCompileOptions new];
    NSString *code=[[NSString alloc]initWithData:data(@(argv[2])) encoding:NSUTF8StringEncoding];
    auto lib=[dev newLibraryWithSource:code options:options error:&error];check(lib!=nil,error.description);
    auto pipeline=[&](NSString *name){NSError *err=nil;auto fn=[lib newFunctionWithName:name];check(fn!=nil,name);
        Pipe p=[dev newComputePipelineStateWithFunction:fn error:&err];check(p!=nil,err.description);return p;};
    Pipe light=pipeline(@"illuminate"),seeds=mode>=2?pipeline(@"discover"):nil;
    if(n<0)return 0;
    auto rp=[MTLRenderPipelineDescriptor new];rp.vertexFunction=[lib newFunctionWithName:@"projectMesh"];rp.fragmentFunction=[lib newFunctionWithName:@"deferred"];
    rp.depthAttachmentPixelFormat=MTLPixelFormatDepth32Float;
    auto flags=MTLTextureUsageRenderTarget|MTLTextureUsageShaderRead;
    Texture depth=image(MTLPixelFormatDepth32Float,flags),g[3];
    for(int i=0;i<3;i++)g[i]=image(rp.colorAttachments[i].pixelFormat=MTLPixelFormatRGBA16Float,flags);
    auto surface=[dev newRenderPipelineStateWithDescriptor:rp error:&error];check(surface!=nil,error.description);
    auto ds=[MTLDepthStencilDescriptor new];ds.depthCompareFunction=MTLCompareFunctionGreater;ds.depthWriteEnabled=YES;
    auto depthState=[dev newDepthStencilStateWithDescriptor:ds];
    auto output=image(MTLPixelFormatRGBA8Unorm,MTLTextureUsageShaderRead|MTLTextureUsageShaderWrite);
    // Native host consumer owns this final texture and waits for it each frame.
    double shader=us();
    NSDictionary *scene=json(file(@"scene.json"));NSArray *track=json(file(@"frames.json"));
    auto upload=[&](NSString *s){NSData *b=data(file(s));Buf x=buf(b.length);memcpy(x.contents,b.bytes,b.length);return x;};
    Buf vertices=upload(scene[@"vertices"]),indices=upload(scene[@"indices"]);
    auto loader=[[MTKTextureLoader alloc]initWithDevice:dev];
    NSMutableDictionary *maps=[NSMutableDictionary dictionary];
    auto white=[dev newTextureWithDescriptor:[MTLTextureDescriptor texture2DDescriptorWithPixelFormat:MTLPixelFormatRGBA8Unorm width:1 height:1 mipmapped:NO]];
    uint32_t one=~0u;[white replaceRegion:MTLRegionMake2D(0,0,1,1) mipmapLevel:0 withBytes:&one bytesPerRow:4];
    std::vector<Material> mats;
    for(NSDictionary *m in scene[@"materials"]){
        check([m[@"cutoff"] floatValue]<0&&![m[@"blend"] boolValue],@"opaque required");
        Material a={};a.d.base=vec(m[@"base"]);a.d.finish={[m[@"metallic"] floatValue],[m[@"roughness"] floatValue],0,0};
        if(m[@"emissive"])a.d.emission=vec(m[@"emissive"]);
        int i=0;for(NSString *key in @[@"texture",@"mrTexture",@"emissiveTexture"]){
            id path=m[key];a.tex[i]=white;
            if(path&&path!=NSNull.null){
                NSString *tag=[NSString stringWithFormat:@"%d%@",i==1,path];
                if(!maps[tag]){
                    Texture tex=[loader newTextureWithContentsOfURL:[NSURL fileURLWithPath:file(path)] options:@{
                        MTKTextureLoaderOptionSRGB:@(i!=1),MTKTextureLoaderOptionOrigin:MTKTextureLoaderOriginTopLeft,
                        MTKTextureLoaderOptionGenerateMipmaps:@YES} error:&error];
                    check(tex!=nil,error.description);maps[tag]=tex;
                }
                a.tex[i]=maps[tag];
            }
            i++;
        }
        mats.push_back(a);
    }
    std::vector<Batch> batches;std::map<int,NSMutableArray*> groups;
    for(NSDictionary *r in scene[@"draws"]){
        Batch b={[r[@"first"] intValue],[r[@"count"] intValue],[r[@"object"] intValue],[r[@"material"] intValue]};
        check(b.count>0&&b.count%3==0&&size_t(b.first+b.count)*4<=indices.length,@"draw");
        b.d=mats.at(b.mat).d;batches.push_back(b);
        auto t=[MTLAccelerationStructureTriangleGeometryDescriptor descriptor];t.opaque=YES;
        t.vertexBuffer=vertices;t.vertexStride=32;t.vertexFormat=MTLAttributeFormatFloat3;
        t.indexBuffer=indices;t.indexBufferOffset=b.first*4;t.indexType=MTLIndexTypeUInt32;t.triangleCount=b.count/3;
        if(!groups[b.obj])groups[b.obj]=[NSMutableArray array];[groups[b.obj] addObject:t];
    }
    double loaded=us();
    auto bottom=[NSMutableArray array];auto objects=[NSMutableArray array];NSUInteger scratchBytes=0;
    NSMutableArray *descriptors=[NSMutableArray array];
    auto allocate=[&](MTLAccelerationStructureDescriptor *d){
        auto size=[dev accelerationStructureSizesWithDescriptor:d];scratchBytes=std::max(scratchBytes,size.buildScratchBufferSize);
        AS a=[dev newAccelerationStructureWithSize:size.accelerationStructureSize];check(a!=nil,@"AS");return a;};
    for(auto &item:groups){
        auto d=[MTLPrimitiveAccelerationStructureDescriptor descriptor];d.geometryDescriptors=item.second;
        [objects addObject:@(item.first)];[descriptors addObject:d];[bottom addObject:allocate(d)];
    }
    Buf instances=buf(groups.size()*sizeof(MTLAccelerationStructureInstanceDescriptor));
    auto topDesc=[MTLInstanceAccelerationStructureDescriptor descriptor];
    topDesc.instancedAccelerationStructures=bottom;topDesc.instanceCount=groups.size();topDesc.instanceDescriptorBuffer=instances;
    AS top=allocate(topDesc);Buf work=buf(scratchBytes,MTLResourceStorageModePrivate);
    CB init=[queue commandBuffer];
    for(NSUInteger i=0;i<bottom.count;i++){
        auto e=[init accelerationStructureCommandEncoder];
        [e buildAccelerationStructure:bottom[i] descriptor:descriptors[i] scratchBuffer:work scratchBufferOffset:0];[e endEncoding];
    }
    [init commit];finish(init);double built=us();
    ApertureDomain domain;Buf atlas=nil;
    if(mode){domain.bounds=pipeline(@"domainBounds");domain.cells=pipeline(@"domainCells");}
    auto compile=[&](){
        domain.roots.clear();domain.contours=true;domain.cores=mode<0;
        domain.compile(dev,atlas,batches,(const float*)vertices.contents,(const unsigned*)indices.contents,true,2);
    };
    if(mode)compile();
    // Independent host owns instance and geometry order. Build the mapping
    // to the original source triangle index once. Only translations change.
    Buf contact=nil;
    if(mode<0){
        check(groups.size()==domain.roots.size()&&batches.size()<16777216,@"contact group layout");
        contact=buf(16*groups.size()+4*batches.size());
        auto info=(float4*)contact.contents;
        auto first=reinterpret_cast<unsigned*>(info+groups.size());
        std::map<int,unsigned> next;
        unsigned total=0,group=0;
        for(auto &entry:groups){info[group++].w=total;next[entry.first]=total;total+=entry.second.count;}
        check(total==batches.size(),@"geometry order");
        for(auto &b:batches)first[next[b.obj]++]=b.first/3;
        if(audit){
            // Verify every contact link stays in the true motion group,
            // using the independently ordered leaf set of that subtree.
            auto node=(float4*)atlas.contents;
            auto bits=ApertureDomain::bits;
            auto p=node+2*bits(node[1].w);
            auto link=reinterpret_cast<unsigned*>(p+bits(p[0].x));
            for(auto &r:domain.roots){
                int obj=batches[r.batch].obj;
                std::unordered_set<unsigned> faces;
                unsigned begin=bits(p[r.shift].w);
                for(unsigned i=begin;i<bits(node[2*begin].w);i++){
                    unsigned ptr=bits(node[2*i+1].w);
                    if(ptr&&!(ptr&0xc0000000u))faces.insert(ptr);
                }
                unsigned index=(unsigned)[objects indexOfObject:@(obj)];
                unsigned cursor=unsigned(info[index].w);
                for(auto &b:batches)if(b.obj==obj){
                    unsigned base=first[cursor++];check(base==unsigned(b.first/3),@"host geometry order");
                    for(unsigned i=0;i<unsigned(b.count/3);i++)check(faces.count(link[base+i]),@"cross-group witness");
                }
            }
        }
    }
    constexpr size_t lawBytes=240*135*2*2*112ull;
    bool temporal=mode>=3&&mode!=9,split=getenv("HOST_SPLIT")!=nullptr;
    Buf history[2]={nil,nil};if(mode>=2)history[0]=buf(lawBytes,MTLResourceStorageModePrivate);
    if(temporal)history[1]=buf(lawBytes,MTLResourceStorageModePrivate);
    Buf stats=audit?buf(64*4*(audit==2?32400:1)):nil,past=audit?buf(16ull*W*H/128*2):nil;
    Buf examples=audit?buf(32ull*524288):nil;
    if(audit)memset(past.contents,0,past.length);
    printf("setup %s %.3f %.3f %.3f %.3f %lu %lu\n",dev.name.UTF8String,shader,loaded-shader,built-loaded,us()-built,(unsigned long)atlas.length,(unsigned long)(mode>=2?(temporal?2:1)*lawBytes:0));
    printf("copy %.3f %zu\n",copiedUS,copiedBytes);
    std::vector<float3> prior;
    for(int t=0;t<n;t++)@autoreleasepool{
        double begin=us();NSDictionary *f=track[first+t];Frame a={};
        a.eye=vec(f[@"eye"]);a.forward=vec(f[@"forward"]);a.right=vec(f[@"right"]);a.up=vec(f[@"up"]);a.tint=vec(f[@"tint"]);
        a.lightCount=(int)[f[@"lights"] count];check(a.lightCount==2,@"two lamps");
        for(int j=0;j<2;j++){NSDictionary *l=f[@"lights"][j];a.light[j]=vec(l[@"position"]);a.lampOptions[j]=vec(l[@"power"]);
            a.lampOptions[j].w=[l[@"radius"] floatValue];check(a.lampOptions[j].w>0,@"sphere");}
        NSArray *offsets=f[@"offsets"];a.history=temporal&&t>0&&!rebuild;
        std::vector<float3> shifts;double delta=0;
        for(NSArray *value in offsets){float3 x=vec(value).xyz;size_t i=shifts.size();
            if(t){float3 y=prior.at(i);double dx=double(x.x)-y.x,dy=double(x.y)-y.y,dz=double(x.z)-y.z;
                delta=std::max(delta,sqrt(dx*dx+dy*dy+dz*dz));}
            shifts.push_back(x);}
        a.displacement=delta?nextafterf(float(delta),INFINITY):0;
        a.rootCount=unsigned(domain.roots.size());
        for(unsigned i=0;i<std::min(32u,a.rootCount);i++){
            auto r=domain.roots[i];a.rootNode[i]=r.node;
            unsigned obj=batches[r.batch].obj;
            if(t&&simd_any(shifts[obj]!=prior[obj]))a.changed|=1u<<i;
        }
        prior=shifts;
        auto inst=(MTLAccelerationStructureInstanceDescriptor*)instances.contents;
        for(unsigned i=0;i<groups.size();i++){
            auto x=shifts.at([objects[i] intValue]);auto &b=inst[i];b={};b.mask=255;b.accelerationStructureIndex=i;
            b.options=MTLAccelerationStructureInstanceOptionOpaque;
            for(int j=0;j<3;j++){b.transformationMatrix.columns[j][j]=1;b.transformationMatrix.columns[3][j]=x[j];}
        }
        int tracked=[f[@"entrant"] intValue];
        a.phase=(unsigned)[objects indexOfObject:@(tracked)];
        for(auto &b:batches){b.d.offset=v4(shifts[b.obj]);b.d.offset.w=float(b.obj==tracked);}
        double changed=us();
        if(contact)for(unsigned i=0;i<groups.size();i++)
            ((float4*)contact.contents)[i].xyz=shifts.at([objects[i] intValue]);
        if(mode){if(rebuild&&t)compile();domain.bind(atlas,batches);}
        if(audit)memset(stats.contents,0,stats.length);
        double bound=us();
        CB camera=[queue commandBuffer];auto as=[camera accelerationStructureCommandEncoder];
        [as buildAccelerationStructure:top descriptor:topDesc scratchBuffer:work scratchBufferOffset:0];[as endEncoding];
        auto pass=[MTLRenderPassDescriptor renderPassDescriptor];
        pass.depthAttachment.texture=depth;pass.depthAttachment.loadAction=MTLLoadActionClear;pass.depthAttachment.clearDepth=0;pass.depthAttachment.storeAction=MTLStoreActionStore;
        for(int i=0;i<3;i++){auto c=pass.colorAttachments[i];c.texture=g[i];c.loadAction=MTLLoadActionDontCare;c.storeAction=MTLStoreActionStore;}
        auto e=[camera renderCommandEncoderWithDescriptor:pass];[e setRenderPipelineState:surface];[e setDepthStencilState:depthState];
        [e setVertexBuffer:vertices offset:0 atIndex:0];[e setVertexBytes:&a length:sizeof(a) atIndex:1];
        for(auto &b:batches){
            [e setVertexBytes:&b.d length:sizeof(b.d) atIndex:2];[e setFragmentBytes:&b.d length:sizeof(b.d) atIndex:0];
            auto &m=mats[b.mat];[e setFragmentTextures:m.tex withRange:NSMakeRange(0,3)];
            [e drawIndexedPrimitives:MTLPrimitiveTypeTriangle indexCount:b.count indexType:MTLIndexTypeUInt32 indexBuffer:indices indexBufferOffset:4*b.first];
        }
        [e endEncoding];[camera commit];
        auto bind=[&](id<MTLComputeCommandEncoder> c){
            [c setBytes:&a length:sizeof(a) atIndex:0];
            [c setBuffer:atlas offset:0 atIndex:1];[c setBuffer:history[temporal?(t&1):0] offset:0 atIndex:2];[c setBuffer:history[temporal?1-(t&1):0] offset:0 atIndex:3];
            [c setBuffer:stats offset:0 atIndex:4];[c setBuffer:past offset:0 atIndex:6];[c setBuffer:examples offset:0 atIndex:7];[c setTexture:depth atIndex:0];[c setTextures:g withRange:NSMakeRange(1,3)];};
        CB setup=nil,baseSetup=nil;
        if(mode){
            setup=[queue commandBuffer];domain.buildCells(setup,a,depth,atlas);
            if(split&&mode>=2){baseSetup=setup;[baseSetup commit];setup=[queue commandBuffer];}
            if(mode>=2){auto c=[setup computeCommandEncoder];[c setComputePipelineState:seeds];bind(c);
                [c dispatchThreads:MTLSizeMake(240*135,2,2) threadsPerThreadgroup:MTLSizeMake(64,1,1)];[c endEncoding];}
            [setup commit];
        }
        CB shade=[queue commandBuffer];auto c=[shade computeCommandEncoder];[c setComputePipelineState:light];bind(c);
        if(contact)[c setBuffer:contact offset:0 atIndex:8];
        [c setAccelerationStructure:top atBufferIndex:5];for(AS b in bottom)[c useResource:b usage:MTLResourceUsageRead];
        [c setTexture:output atIndex:4];
        [c dispatchThreads:MTLSizeMake(W,H,1) threadsPerThreadgroup:MTLSizeMake(8,8,1)];[c endEncoding];[shade commit];
        double issued=us();finish(shade);if(setup)finish(setup);finish(camera);double done=us();
        if(baseSetup){finish(baseSetup);printf("split %.3f %.3f\n",gpu(baseSetup),gpu(setup));}
        struct rusage rss;getrusage(RUSAGE_SELF,&rss);
        printf("frame %d %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %lu %ld %.8g\n",first+t,begin,changed-begin,bound-changed,issued-bound,done-issued,done,
            gpu(camera),setup?gpu(setup):0.,gpu(shade),(unsigned long)dev.currentAllocatedSize,rss.ru_maxrss,a.displacement);
        if(audit==2){
            auto q=(unsigned*)stats.contents;printf("audit");
            for(int i=0;i<64;i++){uint64_t sum=0;for(int j=0;j<32400;j++)sum+=q[64*j+i];printf(" %llu",(unsigned long long)sum);}puts("");
            check(q[63]<=524288,@"dispute capacity");
            if(q[63]){
                auto bytes=[NSData dataWithBytesNoCopy:examples.contents length:32ull*q[63] freeWhenDone:NO];
                check([bytes writeToFile:[NSString stringWithFormat:@"disputes-%d.bin",first+t] atomically:NO],@"disputes");
            }
        }else if(audit){auto q=(unsigned*)stats.contents;printf("audit");for(int i=0;i<64;i++)printf(" %u",q[i]);puts("");
            check(q[63]<=524288,@"example capacity");
            if(mode==8||mode<0){
                auto bytes=[NSData dataWithBytesNoCopy:examples.contents length:32ull*q[63] freeWhenDone:NO];
                check([bytes writeToFile:[NSString stringWithFormat:@"sites-%d.bin",first+t] atomically:NO],@"samples");
            }
        }
        if(capture){
            Buf image=buf(W*H*4);CB save=[queue commandBuffer];auto blit=[save blitCommandEncoder];
            [blit copyFromTexture:output sourceSlice:0 sourceLevel:0 sourceOrigin:MTLOriginMake(0,0,0) sourceSize:MTLSizeMake(W,H,1) toBuffer:image destinationOffset:0 destinationBytesPerRow:W*4 destinationBytesPerImage:W*H*4];
            [blit endEncoding];[save commit];finish(save);
            check([[NSData dataWithBytesNoCopy:image.contents length:image.length freeWhenDone:NO] writeToFile:[NSString stringWithFormat:@"host-%d.rgba",first+t] atomically:NO],@"capture");
        }
        fflush(stdout);
    }
    return 0;
}}
