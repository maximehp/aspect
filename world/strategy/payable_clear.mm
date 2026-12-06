// Standalone Apple harness for known-clear material application only.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
static void need(bool ok, NSError *e=nil){if(!ok){NSLog(@"operation failed %@",e);exit(1);}}
int main(){@autoreleasepool{
    NSError *err=nil;
    id<MTLDevice> d=MTLCreateSystemDefaultDevice();
    NSString *src=[NSString stringWithContentsOfFile:@"clear.metal" encoding:NSUTF8StringEncoding error:&err]; need(src,err);
    double t=NSProcessInfo.processInfo.systemUptime;
    id<MTLLibrary> lib=[d newLibraryWithSource:src options:nil error:&err];need(lib,err);
    id<MTLCommandQueue> q=[d newCommandQueue];
    id<MTLComputePipelineState> pipe[2];
    for(unsigned i=0;i<2;i++){
        id<MTLFunction> f=[lib newFunctionWithName:i?@"parallelSum":@"serialSum"];
        pipe[i]=[d newComputePipelineStateWithFunction:f error:&err];
        need(pipe[i]&&pipe[i].threadExecutionWidth==32,err);
    }
    printf("compile %.6f\n",(NSProcessInfo.processInfo.systemUptime-t)*1000);
    fflush(stdout);
    unsigned n,mode,wide,base,sites,reps;
    NSData *b=[NSData dataWithContentsOfFile:@"basis"];
    need(b.length>0);
    id<MTLBuffer> table=[d newBufferWithBytes:b.bytes length:b.length options:MTLResourceStorageModeShared];
    while(scanf("%u %u %u %u %u %u",&n,&mode,&wide,&base,&sites,&reps)==6){@autoreleasepool{
        NSData *inp=[NSData dataWithContentsOfFile:@"input"];need(inp.length==n*13*16);
        id<MTLBuffer> a=[d newBufferWithBytes:inp.bytes length:inp.length options:MTLResourceStorageModeShared];
        id<MTLBuffer> out=[d newBufferWithLength:n*16 options:MTLResourceStorageModeShared];
        unsigned args[4]={mode,base,sites,n};
        double start=NSProcessInfo.processInfo.systemUptime;
        id<MTLCommandBuffer> cb=[q commandBuffer];
        id<MTLComputeCommandEncoder> e=[cb computeCommandEncoder];
        [e setComputePipelineState:pipe[wide]];[e setBuffer:a offset:0 atIndex:0];
        [e setBuffer:table offset:0 atIndex:1];[e setBuffer:out offset:0 atIndex:2];
        [e setBytes:args length:sizeof(args) atIndex:3];
        for(unsigned i=0;i<reps;i++)[e dispatchThreads:MTLSizeMake(n*(wide?32:1),1,1) threadsPerThreadgroup:MTLSizeMake(128,1,1)];
        [e endEncoding];[cb commit];[cb waitUntilCompleted];need(cb.status==MTLCommandBufferStatusCompleted,cb.error);
        double end=NSProcessInfo.processInfo.systemUptime;
        FILE *f=fopen("value","wb");need(f&&fwrite(out.contents,16,n,f)==n&&!fclose(f));
        printf("%.9f %.9f %llu\n",(cb.GPUEndTime-cb.GPUStartTime)*1000/reps,(end-start)*1000/reps,
               (unsigned long long)(table.length+a.length+out.length));fflush(stdout);
    }}
}}
