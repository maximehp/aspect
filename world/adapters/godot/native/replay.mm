// Isolated native playback. Preload the exact messages sent in the game.
#include <memory>
#include <CommonCrypto/CommonDigest.h>
#define ASPECT_EMBEDDED 1
#include "../../../engine/world.mm"
namespace {
using namespace std;
#include "session.h"
}
int main(int argc,char **argv){
    @autoreleasepool {
        if(argc!=5&&argc!=7)return 2;
        NSString *source=@(argv[1]),*scene=@(argv[2]),*poses=@(argv[3]);
        NSMutableArray *messages=[NSMutableArray array];
        for(int i=0;i<atoi(argv[4]);i++){
            NSString *path=join(poses,[NSString stringWithFormat:@"%06d.json",i]);
            [messages addObject:[[NSString alloc]initWithData:readFile(path) encoding:NSUTF8StringEncoding]];
        }
        auto dev=MTLCreateSystemDefaultDevice();
        auto queue=[dev newCommandQueue];
        auto d=[MTLTextureDescriptor texture2DDescriptorWithPixelFormat:albedo width:W height:H mipmapped:NO];
        d.storageMode=MTLStorageModePrivate;
        d.usage=MTLTextureUsageShaderRead|MTLTextureUsageRenderTarget|MTLTextureUsagePixelFormatView;
        auto target=[dev newTextureWithDescriptor:d];
        NSMutableArray *stats=[NSMutableArray array];
        double last=us();
        for(NSString *message in messages)@autoreleasepool{
            if([message isEqual:@"null"]){render(0,0,nil,nil,nil);continue;}
            NSString *s=render((uint64_t)(__bridge void*)queue,(uint64_t)(__bridge void*)target,source,scene,message);
            if(argc==7&&int(stats.count)==atoi(argv[5])){
                auto buf=[dev newBufferWithLength:W*H*4 options:MTLResourceStorageModeShared];
                auto copy=[queue commandBuffer];auto blit=[copy blitCommandEncoder];
                [blit copyFromTexture:target sourceSlice:0 sourceLevel:0 sourceOrigin:MTLOriginMake(0,0,0)
                    sourceSize:MTLSizeMake(W,H,1) toBuffer:buf destinationOffset:0 destinationBytesPerRow:W*4
                    destinationBytesPerImage:W*H*4];
                [blit endEncoding];[copy commit];[copy waitUntilCompleted];
                check(buf&&copy.status==MTLCommandBufferStatusCompleted,@"inspection readback");
                NSError *err=nil;
                check([[NSData dataWithBytes:buf.contents length:buf.length]
                    writeToFile:@(argv[6]) options:NSDataWritingWithoutOverwriting error:&err],@"inspection file");
            }
            double now=us();
            [stats addObject:[NSString stringWithFormat:@"{\"us\":%.5f,\"metrics\":%@}",now-last,s]];
            last=now;
        }
        for(NSString *s in stats)puts(s.UTF8String);
        render(0,0,nil,nil,nil);
    }
}
