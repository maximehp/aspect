#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <vector>
#include <cmath>
#include <cstdio>
#include <chrono>
using namespace std;
struct Params { unsigned count,lamps,nodes,seed,side,start,batch,depth; };
#define CHECK(x) do { if(!(x)){fprintf(stderr,"failed %s %s\n",#x,err?err.localizedDescription.UTF8String:"");return 1;} }while(0)
int main(int argc,char**argv){@autoreleasepool{
    auto launch=chrono::steady_clock::now();double firstWall=0;
    NSError *err=nil;
    CHECK(argc==2);
    auto dev=MTLCreateSystemDefaultDevice();CHECK(dev);
    NSString *src=[NSString stringWithContentsOfFile:[NSString stringWithUTF8String:argv[1]] encoding:NSUTF8StringEncoding error:&err];
    CHECK(src);
    auto opt=[MTLCompileOptions new];opt.fastMathEnabled=NO;
    auto lib=[dev newLibraryWithSource:src options:opt error:&err];CHECK(lib);
    auto pipe=[dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"render"] error:&err];CHECK(pipe);
    auto queue=[dev newCommandQueue];CHECK(queue);
    Params p;CHECK(fread(&p,sizeof(p),1,stdin)==1);
    id<MTLBuffer> inputs[3];
    for(int j=0;j<3;j++){
        unsigned bytes;CHECK(fread(&bytes,4,1,stdin)==1);
        inputs[j]=[dev newBufferWithLength:bytes options:MTLResourceStorageModeShared];
        CHECK(inputs[j]&&fread(inputs[j].contents,bytes,1,stdin)==1);
    }
    auto out=[dev newBufferWithLength:48ull*p.count options:MTLResourceStorageModeShared];CHECK(out);
    vector<double> sum(9ull*p.count);
    unsigned spp=p.side*p.side,batch=p.batch;
    double gpu=0,first=0,worst=0;vector<double> service;
    for(p.start=0;p.start<spp;p.start+=p.batch){@autoreleasepool{
        p.batch=min(batch,spp-p.start);
        auto cb=[queue commandBuffer];auto enc=[cb computeCommandEncoder];
        [enc setComputePipelineState:pipe];[enc setBytes:&p length:sizeof(p) atIndex:0];
        for(int j=0;j<3;j++)[enc setBuffer:inputs[j] offset:0 atIndex:j+1];
        [enc setBuffer:out offset:0 atIndex:4];
        [enc dispatchThreads:MTLSizeMake(p.count,1,1) threadsPerThreadgroup:MTLSizeMake(min((NSUInteger)128,pipe.maxTotalThreadsPerThreadgroup),1,1)];
        [enc endEncoding];[cb commit];[cb waitUntilCompleted];err=cb.error;
        CHECK(cb.status==MTLCommandBufferStatusCompleted);
        double dt=cb.GPUEndTime-cb.GPUStartTime;service.push_back(dt);gpu+=dt;worst=max(worst,dt);if(!p.start){
            first=dt;
            firstWall=chrono::duration<double>(chrono::steady_clock::now()-launch).count();
        }
        float *v=(float*)out.contents;
        for(size_t i=0;i<3ull*p.count;i++)for(int c=0;c<3;c++)sum[3*i+c]+=v[4*i+c];
    }}
    vector<float> rgb(3ull*p.count);
    for(int plane=0;plane<3;plane++){
        for(size_t i=0;i<p.count;i++)for(int c=0;c<3;c++){
            float v=sum[9*i+3*plane+c]/spp;CHECK(isfinite(v)&&v>=0);rgb[3*i+c]=v;
        }
        CHECK(fwrite(rgb.data(),4,rgb.size(),stdout)==rgb.size());
    }
    CHECK(fflush(stdout)==0);
    fprintf(stderr,"{\"child_to_first_batch_s\":%.9g,\"batch_gpu_s\":[",firstWall);
    for(size_t i=0;i<service.size();i++)fprintf(stderr,"%s%.9g",i?",":"",service[i]);
    fprintf(stderr,"],\"device\":\"%s\",\"gpu_s\":%.8f,\"first_gpu_s\":%.8f,\"max_gpu_s\":%.8f,\"allocated_metal_bytes\":%llu}\n",dev.name.UTF8String,gpu,first,worst,(unsigned long long)dev.currentAllocatedSize);
    return 0;
}}
