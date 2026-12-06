#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <cstdio>
// Public discovery only. A failed reading is never an observed zero.
int main(){@autoreleasepool{
    auto d=MTLCreateSystemDefaultDevice();
    if(!d)return 1;
    printf("device %s registry %llu maximumBuffer %lu recommendedWorkingSet %llu\n",
        d.name.UTF8String,d.registryID,(unsigned long)d.maxBufferLength,d.recommendedMaxWorkingSetSize);
    for(unsigned i=0;i<=4;i++)
        printf("boundary %u %d\n",i,[d supportsCounterSampling:(MTLCounterSamplingPoint)i]);
    for(id<MTLCounterSet> set in d.counterSets){
        printf("set %s",set.name.UTF8String);
        for(id<MTLCounter> c in set.counters)printf(" %s",c.name.UTF8String);
        auto spec=[MTLCounterSampleBufferDescriptor new];
        spec.sampleCount=4;spec.storageMode=MTLStorageModeShared;spec.counterSet=set;
        NSError *err=nil;
        auto b=[d newCounterSampleBufferWithDescriptor:spec error:&err];
        printf(" allocation %s\n",b?"ok":err.localizedDescription.UTF8String);
    }
}}
