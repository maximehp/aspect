// Optional presentation probe. Uses only the public Godot extension ABI and
// Metal texture handle. The Godot device has drained before each copy.
#import <AppKit/AppKit.h>
#import <Metal/Metal.h>
#import <QuartzCore/QuartzCore.h>
#include "gdextension_interface.h"
#include <atomic>
#include <cstdlib>
#include <cstdio>

static NSWindow *window;
static CAMetalLayer *layer;
static id<MTLCommandQueue> queue;
static id<MTLRenderPipelineState> pipeline;
static double request;
static std::atomic<int> pending{0};
static void require(bool ok,const char *why) {
    if (!ok) { fprintf(stderr,"ERROR present %s\n",why); abort(); }
}
static void setup(id<MTLTexture> src) {
    window=[[NSWindow alloc] initWithContentRect:NSMakeRect(0,0,960,540)
        styleMask:NSWindowStyleMaskTitled backing:NSBackingStoreBuffered defer:NO];
    window.title=@"Godot native output · presentation probe";
    layer=[CAMetalLayer layer];
    layer.device=src.device;
    layer.pixelFormat=MTLPixelFormatBGRA8Unorm;
    layer.colorspace=CGColorSpaceCreateWithName(kCGColorSpaceSRGB);
    layer.displaySyncEnabled=YES;
    NSView *view=window.contentView;
    view.wantsLayer=YES;
    view.layer=layer;
    [window center];
    [window makeKeyAndOrderFront:nil];
    [window orderFrontRegardless];
    layer.drawableSize=CGSizeMake(3840,2160);
    queue=[src.device newCommandQueue];
    NSString *code=@"#include <metal_stdlib>\nusing namespace metal;\n"
      "vertex float4 vs(uint i [[vertex_id]]) {return float4(i==1?3.0:-1.0,i==2?3.0:-1.0,0,1);}\n"
      "fragment float4 fs(float4 p [[position]],texture2d<float,access::read> t [[texture(0)]])"
      "{return float4(t.read(uint2(p.xy)).rgb,1);}";
    NSError *error=nil;
    id<MTLLibrary> lib=[src.device newLibraryWithSource:code options:nil error:&error];
    require(lib!=nil,error.localizedDescription.UTF8String);
    MTLRenderPipelineDescriptor *desc=[MTLRenderPipelineDescriptor new];
    desc.vertexFunction=[lib newFunctionWithName:@"vs"];
    desc.fragmentFunction=[lib newFunctionWithName:@"fs"];
    desc.colorAttachments[0].pixelFormat=layer.pixelFormat;
    pipeline=[src.device newRenderPipelineStateWithDescriptor:desc error:&error];
    require(pipeline!=nil,error.localizedDescription.UTF8String);
    fprintf(stderr,"DISPLAY source_format=%lu points=960x540 backing_scale=%.3f maximum_hz=%ld drawable=3840x2160 sync=1\n",
        (unsigned long)src.pixelFormat,window.backingScaleFactor,(long)window.screen.maximumFramesPerSecond);
}
static void present(long frame,id<MTLTexture> src) {
    double ready=CACurrentMediaTime(),begin=request;
    require(src.width==3840 && src.height==2160,"source size");
    require(src.pixelFormat==MTLPixelFormatRGBA8Unorm || src.pixelFormat==MTLPixelFormatBGRA8Unorm,"source must hold display codes");
    if (!window) setup(src);
    id<CAMetalDrawable> d=[layer nextDrawable];
    require(d && d.texture.width==3840 && d.texture.height==2160,"drawable size");
    double acquired=CACurrentMediaTime();
    fprintf(stderr,"OCCLUSION %ld %lu\n",frame,(unsigned long)window.occlusionState);
    id<MTLCommandBuffer> cb=[queue commandBuffer];
    MTLRenderPassDescriptor *pass=[MTLRenderPassDescriptor renderPassDescriptor];
    pass.colorAttachments[0].texture=d.texture;
    pass.colorAttachments[0].loadAction=MTLLoadActionDontCare;
    pass.colorAttachments[0].storeAction=MTLStoreActionStore;
    id<MTLRenderCommandEncoder> enc=[cb renderCommandEncoderWithDescriptor:pass];
    [enc setRenderPipelineState:pipeline];
    [enc setFragmentTexture:src atIndex:0];
    [enc drawPrimitives:MTLPrimitiveTypeTriangle vertexStart:0 vertexCount:3];
    [enc endEncoding];
    pending++;
    [d addPresentedHandler:^(id<MTLDrawable> shown) {
        fprintf(stderr,"SHOWN %ld %.9f %.9f\n",frame,shown.presentedTime,CACurrentMediaTime());
        pending--;
    }];
    [cb presentDrawable:d];
    [cb commit];
    [CATransaction flush];
    [cb waitUntilCompleted]; // source can now be reused by Godot
    require(cb.status==MTLCommandBufferStatusCompleted,"copy failed");
    fprintf(stderr,"COPY %ld %.9f %.9f %.9f %.9f %.9f %.9f\n",frame,begin,ready,acquired,
        cb.GPUStartTime,cb.GPUEndTime,CACurrentMediaTime());
}
static GDExtensionInterfaceGetProcAddress api;
static GDExtensionClassLibraryPtr library;
static GDExtensionTypeFromVariantConstructorFunc as_int;
static GDExtensionInterfaceVariantNewNil nil_value;
static uintptr_t cls,parent,method;
static void call(void*,void*,const GDExtensionConstVariantPtr *args,GDExtensionInt n,
                 GDExtensionVariantPtr result,GDExtensionCallError *err) {
    require(n==2 && NSThread.isMainThread,"arguments or thread");
    int64_t frame=0,handle=0;
    as_int(&frame,const_cast<void*>(args[0]));
    as_int(&handle,const_cast<void*>(args[1]));
    @autoreleasepool {
        if (handle==0) request=CACurrentMediaTime();
        else if (handle==-1) fprintf(stderr,"PENDING %d\n",pending.load());
        else present(frame,(__bridge id<MTLTexture>)(void*)handle);
    }
    nil_value(result);
    err->error=GDEXTENSION_CALL_OK;
}
#define GET(T,N) reinterpret_cast<GDExtensionInterface##T>(api(N))
static void init(void*,GDExtensionInitializationLevel level) {
    if (level!=GDEXTENSION_INITIALIZATION_SCENE) return;
    auto name=GET(StringNameNewWithLatin1Chars,"string_name_new_with_latin1_chars");
    name(&cls,"WorldPresenter",true);
    name(&parent,"Object",true);
    name(&method,"mark",true);
    as_int=GET(GetVariantToTypeConstructor,"get_variant_to_type_constructor")(GDEXTENSION_VARIANT_TYPE_INT);
    nil_value=GET(VariantNewNil,"variant_new_nil");
    GDExtensionClassCreationInfo6 info={};
    info.is_abstract=true;
    info.is_exposed=true;
    info.free_instance_func=[](void*,void*){};
    GET(ClassdbRegisterExtensionClass6,"classdb_register_extension_class6")(library,&cls,&parent,&info);
    GDExtensionClassMethodInfo m={};
    m.name=&method;
    m.call_func=call;
    m.method_flags=GDEXTENSION_METHOD_FLAG_NORMAL|GDEXTENSION_METHOD_FLAG_STATIC|GDEXTENSION_METHOD_FLAG_VARARG;
    GET(ClassdbRegisterExtensionClassMethod,"classdb_register_extension_class_method")(library,&cls,&m);
}
static void end(void*,GDExtensionInitializationLevel level) {
    if (level!=GDEXTENSION_INITIALIZATION_SCENE) return;
    require(pending.load()==0,"presentation callback still outstanding");
    [window orderOut:nil];
    GET(ClassdbUnregisterExtensionClass,"classdb_unregister_extension_class")(library,&cls);
}
extern "C" GDExtensionBool world_present_init(GDExtensionInterfaceGetProcAddress get,
    GDExtensionClassLibraryPtr lib,GDExtensionInitialization *out) {
    api=get; library=lib;
    out->minimum_initialization_level=GDEXTENSION_INITIALIZATION_SCENE;
    out->initialize=init; out->deinitialize=end; out->userdata=nullptr;
    return true;
}
