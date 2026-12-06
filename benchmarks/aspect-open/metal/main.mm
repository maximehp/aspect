#import <Cocoa/Cocoa.h>
#import <Metal/Metal.h>
#import <QuartzCore/CAMetalLayer.h>
#import <simd/simd.h>
#include <algorithm>
#include <vector>
#include <numeric>
#include <sys/resource.h>
#include "shared.h"
using namespace std;
using T=simd_float3;
constexpr int W=3840,H=2160;
static void check(bool b,const char *why){if(!b){fprintf(stderr,"%s\n",why);exit(1);}}
static double now(){return CACurrentMediaTime();}
static void logRow(NSDictionary *x){
    NSData *d=[NSJSONSerialization dataWithJSONObject:x options:0 error:nullptr];
    check(d!=nil,"JSON output");flockfile(stdout);fwrite(d.bytes,1,d.length,stdout);puts("");fflush(stdout);funlockfile(stdout);
}
static V vec(NSArray *a,int i){V v;for(int j=0;j<4;j++){v[j]=[a[i+j] floatValue];check(isfinite(v[j]),"nonfinite pose");}return v;}
static Camera camera(NSArray *a){check(a.count==16,"basis");Camera c={vec(a,0),vec(a,4),vec(a,8),vec(a,12)};check(c.eye.w==W&&c.f.w==H&&simd_length(c.f.xyz)>.99f&&simd_length(c.r.xyz)>0&&simd_length(c.u.xyz)>0,"camera");return c;}
static NSArray *basis(Camera c){NSMutableArray *a=[NSMutableArray array];for(V v:{c.eye,c.f,c.r,c.u})for(int i=0;i<4;i++)[a addObject:@(v[i])];return a;}
struct State{Camera cam;float e[5];};
static float clamp1(float x){return fmaxf(-1,fminf(1,x));}
static void steer(Camera *cam,float yaw,float pitch,float forward,float right,float up) {
    simd_float3 f=cam->f.xyz;
    float a=atan2f(f.x,-f.z)+yaw;
    float b=fmaxf(-1.55334f,fminf(1.55334f,asinf(clamp1(f.y))+pitch));
    simd_float3 r={cosf(a),0,sinf(a)};
    f=(simd_float3){sinf(a)*cosf(b),sinf(b),-cosf(a)*cosf(b)};
    cam->eye.xyz+=forward*f+right*r+(simd_float3){0,up,0};
    cam->f.xyz=f;
    cam->r.xyz=r*simd_length(cam->r.xyz);
    cam->u.xyz=simd_cross(r,f)*simd_length(cam->u.xyz);
}
struct Row{V v[6][3];};
static T point(Face f,bool hi){
    T p;p[int(f.ax.x)]=f.ax.w;p[int(f.ax.y)]=f.box[hi?2:0];p[int(f.ax.z)]=f.box[hi?3:1];return p;
}
static int build(Node *tree,int &n,Face *fs,int *ids,int count){
    int root=n++;T lo=1e6f,hi=-1e6f;
    for(int i=0;i<count;i++){Face f=fs[ids[i]];lo=simd_min(lo,point(f,false));hi=simd_max(hi,point(f,true));}
    if(count>1){
        T d=hi-lo;int k=d.x>d.y?0:1;if(d.z>d[k])k=2;
        auto center=[&](int j){return point(fs[j],false)[k]+point(fs[j],true)[k];};
        int m=count/2;nth_element(ids,ids+m,ids+count,[&](int a,int b){return center(a)<center(b);});
        build(tree,n,fs,ids,m);build(tree,n,fs,ids+m,count-m);
    }
    tree[root]={simd_make_float4(lo-1e-5f,float(n)),simd_make_float4(hi+1e-5f,count==1?float(*ids):-1.f)};
    return root;
}
struct Slot{
    id<MTLBuffer> buf[9],audit,links,temp; double discover;
    id<MTLTexture> color,linear; double prep,encode;int packet,input;
    id<MTLCommandBuffer> cb;
    State state;int index;double start,submit,done,cpu;
    dispatch_semaphore_t ready;
};
static bool held[128],quit=false,reset=false;
static void events(State &s,Camera home,float dt){
    NSEvent *e;
    while((e=[NSApp nextEventMatchingMask:NSEventMaskAny untilDate:[NSDate distantPast] inMode:NSDefaultRunLoopMode dequeue:YES])){
        if(e.type==NSEventTypeKeyDown||e.type==NSEventTypeKeyUp){
            NSString *str=e.charactersIgnoringModifiers.lowercaseString;if(!str.length)continue;
            int c=[str characterAtIndex:0];if(c==27)quit=true;
            if(c>=NSUpArrowFunctionKey&&c<=NSRightArrowFunctionKey)c="ikjl"[c-NSUpArrowFunctionKey];
            if(c<128)held[c]=e.type==NSEventTypeKeyDown;
            if(c=='r')reset=true;
        }else [NSApp sendEvent:e];
    }
    if(!NSApp.active)memset(held,0,sizeof held);
    if(reset){s={home};reset=false;}
    auto axis=[](int a,int b){return int(held[b])-int(held[a]);};
    if(axis('j','l')||axis('k','i')||axis('s','w')||axis('a','d')||axis('q','e'))
        steer(&s.cam,dt*axis('j','l'),dt*axis('k','i'),2*dt*axis('s','w'),2*dt*axis('a','d'),2*dt*axis('q','e'));
    for(int i=0;i<5;i++)s.e[i]=clamp1(s.e[i]+dt*axis("13579"[i],"24680"[i]));
}
// Layout, topology and quadrature are immutable for one invocation.
// Discover mobile operands from the entire affine program. Verify the
// remaining geometric keys on each submission, including out-of-program edits.
struct Keys {
    Face old[512]={}; V lamps[32]={};
    bool dynamic[512]={},started=false;
    int movingLights=0,probe=-1,panel=-1;
    bool enabled=true,audit=false;
    Keys(const vector<Row>&data,int n,int lights){
        for(int j=0;j<n;j++){
            auto &r=data[1+lights+j];
            for(int k=1;k<=5;k++)dynamic[j]|=simd_any(r.v[k][0]!=V{})||simd_any(r.v[k][1]!=V{});
        }
        for(int l=0;l<lights;l++){
            auto &r=data[1+l];
            for(int k=1;k<=5;k++)if(simd_any(r.v[k][0]!=V{})||r.v[k][1].w!=0)movingLights|=1<<l;
        }
    }
    void bind(Params &s,Face *f){
        bool dirty=!started;
        s.movers=0;
        for(int j=0;j<s.count;j++){
            if(started&&!dynamic[j]&&(simd_any(old[j].ax!=f[j].ax)||simd_any(old[j].box!=f[j].box))){
                dynamic[j]=true;dirty=true;
            }
            old[j]=f[j];f[j].moving=dynamic[j];
            if(dynamic[j])s.ids[s.movers++]=j;
        }
        for(int l=0;l<s.lights;l++)if(!(movingLights&(1<<l))&&started&&
            (simd_any(lamps[2*l]!=s.panel[2*l])||lamps[2*l+1].w!=s.panel[2*l+1].w)){
            movingLights|=1<<l;dirty=true;
        }
        memcpy(lamps,s.panel,sizeof lamps);
        s.mobileLights=movingLights;s.keep=enabled&&s.movers<s.count;
        s.fill=s.keep&&dirty;s.audit=audit;started=true;
    }
};

#include "input.h"
int main(int argc,char **argv){@autoreleasepool{
    double launch=now();
    NSString *file=nil,*capture=@"",*dir=[NSProcessInfo.processInfo.arguments[0] stringByDeletingLastPathComponent];
    int tier=16,depth=1,frames=0,start=0,repeat=1,orders=0;
    bool live=false,interactive=false,linear=false,glints=false,fresh=false,audit=false;
    for(int i=1;i<argc;i++){
        NSString *arg=@(argv[i]);
        auto value=[&](){check(++i<argc,"missing option value");return @(argv[i]);};
        auto number=[&](){NSString *v=value();NSScanner *sc=[NSScanner scannerWithString:v];int n;
            check([sc scanInt:&n]&&sc.isAtEnd&&n>=0,"expected nonnegative integer");return n;};
        if([arg isEqual:@"--input"])file=value();
        else if([arg isEqual:@"--source"])dir=value();
        else if([arg isEqual:@"--capture"])capture=value();
        else if([arg isEqual:@"--tier"])tier=number();
        else if([arg isEqual:@"--depth"])depth=number();
        else if([arg isEqual:@"--orders"])orders=number();
        else if([arg isEqual:@"--frames"])frames=number();
        else if([arg isEqual:@"--start"])start=number();
        else if([arg isEqual:@"--repeat"])repeat=number();
        else if([arg isEqual:@"--window"])live=true;
        else if([arg isEqual:@"--play"])interactive=live=true;
        else if([arg isEqual:@"--linear"])linear=true;
        else if([arg isEqual:@"--glints"])glints=true;
        else if([arg isEqual:@"--fresh"])fresh=true;
        else if([arg isEqual:@"--audit"])audit=true;
        else check(false,"unknown argument");
    }
#ifdef COMPETITOR
    fresh=true;
    bool validTier=tier==101||tier==102||tier==111||tier==112||tier==121||tier==122;
#else
    bool validTier=tier<=16;
#endif
    check(file&&validTier&&depth>=1&&depth<=3&&repeat&&(!glints||tier==16)&&
        (!(linear||audit)||capture.length)&&!(live&&capture.length),"invalid options, see aspect-open/README.md");
    if(capture.length)check([[NSFileManager defaultManager] createDirectoryAtPath:capture withIntermediateDirectories:YES attributes:nil error:nullptr],"capture directory");
    NSData *bytes=[NSData dataWithContentsOfFile:file];NSString *sha=digest(bytes);
    NSDictionary *scene=[NSJSONSerialization JSONObjectWithData:bytes options:0 error:nullptr];
    NSArray *keys=scene[@"controls"],*poses=scene[@"frames"];
    check(keys.count==5,"controls");
    Camera home=camera(scene[@"basis"]);State state={home};
    int block=frames?frames:int(poses.count)-start;
    if(interactive){check(!start&&!frames&&repeat==1,"play uses root home");frames=0;}
    else {
        check(block>0&&int64_t(start)+block<=poses.count&&int64_t(block)*repeat+start<INT_MAX,"frame range");
        frames=block*repeat;
    }
    int density=tier>=8?24:tier>=7?14:tier>=6?9:5,taps=tier<2?0:tier>=8?6:tier>=7?4:2;
    int bounce=tier<3?0:tier>=8?64:tier>=7?32:8,lon=tier>=7?256:128;
    if(tier>=9){
        density=tier==9?9:tier==10?9:tier==11?11:16;
        taps=tier==9?2:tier==10?4:tier==11?5:7;
        bounce=tier==9?8:tier==10?10:tier==11?12:32;
        lon=160;
    }
    if(tier>=13){density=tier==14?12:8;taps=4;bounce=tier==14?16:8;}
#ifdef COMPETITOR
    density=tier%10==1?6:10;taps=4;bounce=8;
#endif
    vector<Packet> packets;packets.emplace_back(scene,density);
    for(NSDictionary *p in scene[@"replacements"])packets.emplace_back(p,density);
    int maxCount=0,maxLights=0;size_t sites=0;
    for(auto &p:packets){maxCount=max(maxCount,p.count);maxLights=max(maxLights,p.lights);sites=max(sites,p.owner.size());}
    id<MTLDevice> dev=MTLCreateSystemDefaultDevice();check(dev!=nil,"Metal required");
    id<MTLCommandQueue> queue=[dev newCommandQueue];NSError *err=nil;
    auto source=[&](NSString *name){NSString *s=[NSString stringWithContentsOfFile:[dir stringByAppendingPathComponent:name] encoding:NSUTF8StringEncoding error:nullptr];check(s!=nil,"shader file");return s;};
    if(!orders)orders=tier==16?4:1;
    check(orders>=1&&orders<=8&&(orders==1||tier==16),"orders 1..8, extra returns require tier 16");

#ifdef COMPETITOR
    NSString *shader=source(@"../conventional/compare.metal");
#else
    NSString *shader=source(@"shader.metal");
#endif
    for(NSString *name in @[@"shared.h",@"finish.inc"])shader=[shader stringByReplacingOccurrencesOfString:[NSString stringWithFormat:@"#include \"%@\"",name] withString:source(name)];
    MTLCompileOptions *opt=[MTLCompileOptions new];opt.preprocessorMacros=@{@"LINEAR":@(int(linear)),@"GLINTS":@(int(glints)),@"TIER":@(tier),@"MORE":@(orders>1?1:0)};
    id<MTLLibrary> lib=[dev newLibraryWithSource:shader options:opt error:&err];check(lib!=nil,err.localizedDescription.UTF8String);
    auto compute=[&](NSString *name){NSError *e=nil;auto p=[dev newComputePipelineStateWithFunction:[lib newFunctionWithName:name] error:&e];check(p!=nil,e.localizedDescription.UTF8String);return p;};
    auto fmt=MTLPixelFormatBGRA8Unorm,ds=MTLPixelFormatDepth32Float_Stencil8;
#ifndef COMPETITOR
    id<MTLComputePipelineState> onward=orders>1?compute(@"onward"):nil;
    auto direct=compute(@"direct"),exchange=compute(@"exchange"),bronze=compute(@"bronze");

    MTLRenderPipelineDescriptor *rp=[MTLRenderPipelineDescriptor new];rp.vertexFunction=[lib newFunctionWithName:@"project"];rp.fragmentFunction=[lib newFunctionWithName:@"shade"];
    if(linear)rp.colorAttachments[1].pixelFormat=MTLPixelFormatRGBA32Float;
    rp.colorAttachments[0].pixelFormat=fmt;rp.depthAttachmentPixelFormat=rp.stencilAttachmentPixelFormat=ds;
    auto pipeline=[dev newRenderPipelineStateWithDescriptor:rp error:&err];check(pipeline!=nil,err.localizedDescription.UTF8String);
    auto depthState=[&](int mode){
        MTLDepthStencilDescriptor *d=[MTLDepthStencilDescriptor new];d.depthCompareFunction=MTLCompareFunctionLess;d.depthWriteEnabled=YES;
        MTLStencilDescriptor *st=[MTLStencilDescriptor new];st.stencilCompareFunction=mode==2?MTLCompareFunctionEqual:MTLCompareFunctionAlways;
        st.depthStencilPassOperation=mode==1?MTLStencilOperationReplace:MTLStencilOperationKeep;d.frontFaceStencil=d.backFaceStencil=st;
        return [dev newDepthStencilStateWithDescriptor:d];
    };
    auto solid=depthState(0),water=depthState(1),fold=depthState(2);
#endif
    auto texture=[&](MTLPixelFormat format,MTLStorageMode mode){
        auto d=[MTLTextureDescriptor texture2DDescriptorWithPixelFormat:format width:W height:H mipmapped:NO];d.storageMode=mode;d.usage=MTLTextureUsageRenderTarget;
        auto t=[dev newTextureWithDescriptor:d];check(t!=nil,"texture allocation");return t;
    };
    auto z=texture(ds,MTLStorageModeMemoryless);
    NSWindow *window=nil;CAMetalLayer *layer=nil;
    if(live){
        [NSApplication sharedApplication];[NSApp setActivationPolicy:NSApplicationActivationPolicyRegular];
        window=[[NSWindow alloc]initWithContentRect:NSMakeRect(0,0,1152,648) styleMask:NSWindowStyleMaskTitled|NSWindowStyleMaskClosable|NSWindowStyleMaskResizable backing:NSBackingStoreBuffered defer:NO];
        window.releasedWhenClosed=NO;window.title=[NSString stringWithFormat:@"Aspect Hybrid · %@ · tier %d · WASD QE arrows · 1–0 edits · R reset · Esc",scene[@"scene"],tier];
        layer=[CAMetalLayer layer];layer.device=dev;layer.pixelFormat=fmt;window.contentView.wantsLayer=YES;window.contentView.layer=layer;layer.drawableSize=CGSizeMake(W,H);
        [window center];[window makeKeyAndOrderFront:nil];[NSApp finishLaunching];[NSApp activateIgnoringOtherApps:YES];
    }
    Slot slots[3]={};
    auto buffer=[&](size_t n,bool priv){auto b=[dev newBufferWithLength:max(n,size_t(16)) options:priv?MTLResourceStorageModePrivate:MTLResourceStorageModeShared];check(b!=nil,"buffer allocation");return b;};
    double keyStart=now();Keys motion(packets[0].data,packets[0].count,packets[0].lights);motion.enabled=!fresh;motion.audit=audit;int current=-1;
    check(sites*maxLights*(taps*taps+1)<INT_MAX&&sites*2*bounce<INT_MAX,"cache indexing");
    auto shadows=buffer(motion.enabled?8*sites*maxLights*(taps*taps+1):16,true);
    auto flights=buffer(motion.enabled?8*sites*2*bounce:16,true);
    auto changes=buffer(motion.audit?shadows.length/2:16,true);auto donors=buffer(motion.audit?flights.length/2:16,true);
    logRow(@{@"type":@"storage",@"setupMs":@(1000*(now()-keyStart)),@"bytes":@(shadows.length+flights.length),@"probe":@(motion.probe),@"panel":@(motion.panel)});
    for(auto &p:packets){p.owners=buffer(p.owner.size()*4,false);memcpy(p.owners.contents,p.owner.data(),p.owner.size()*4);}
    for(int i=0;i<depth;i++){
        Slot &v=slots[i];v.ready=dispatch_semaphore_create(0);
        v.audit=buffer(64,false);v.buf[0]=buffer(sizeof(Params),false);v.buf[1]=buffer(maxCount*sizeof(Face),false);v.buf[2]=buffer(2*maxCount*sizeof(Node),false);
        v.buf[3]=buffer(tier?sites*16:16,!motion.audit);v.buf[4]=bounce?buffer(sites*16,!motion.audit):v.buf[3];v.buf[6]=buffer(tier>=5&&tier<9?16*lon*(1+lon/2):16,true);
        if(orders>1){v.links=buffer(32*sites*bounce,!motion.audit);v.temp=buffer(16*sites,true);}
        v.buf[8]=buffer(tier>=13?sites*16:16,!motion.audit);
        if(linear)v.linear=texture(MTLPixelFormatRGBA32Float,MTLStorageModeShared);
        if(!live)v.color=texture(fmt,capture.length?MTLStorageModeShared:MTLStorageModePrivate);
    }
#ifdef COMPETITOR
#define COMP_INIT
#include "../conventional/host.inc"
#undef COMP_INIT
#endif
    logRow(@{@"type":@"config",@"launch":@(launch),@"sha256":sha,@"fresh":@(fresh),@"glints":@(glints),@"linear":@(linear),@"audit":@(audit),@"start":@(start),@"block":@(block),@"repeat":@(repeat),@"validation":@"completion",@"returns":@(orders),@"extraBytes":@(orders>1?depth*sites*(32*bounce+16):0),@"room":scene[@"scene"],@"device":dev.name,@"tier":@(tier),@"depth":@(depth),@"sites":@(sites),@"density":@(density),@"taps":@(taps),@"bounce":@(bounce),@"lon":@(lon),@"width":@(W),@"height":@(H),@"capture":@(capture.length>0),@"live":@(live)});
    double first=0,last=0,prev=now();int submitted=0,completed=0;
    auto drain=[&](Slot &v){
        dispatch_semaphore_wait(v.ready,DISPATCH_TIME_FOREVER);
        check(v.cb.status==MTLCommandBufferStatusCompleted,v.cb.error.localizedDescription.UTF8String?:"GPU failure");
        last=max(last,v.done);completed++;
        Params &m=*(Params*)v.buf[0].contents;
        NSMutableArray *counts=[NSMutableArray array];
        if(m.audit){
            for(int i=0;i<13;i++)[counts addObject:@(((unsigned*)v.audit.contents)[i])];
            if(orders>1&&(v.index==start||v.index==start+frames-1)){
                NSString *file=[capture stringByAppendingPathComponent:[NSString stringWithFormat:@"%d.links",v.index]];
                NSData *links=[NSData dataWithBytes:v.links.contents length:v.links.length];
                check([links writeToFile:file options:NSDataWritingWithoutOverwriting error:nullptr],"link dump");
            }
            for(int k:{3,4}){
                NSString *path=[capture stringByAppendingPathComponent:[NSString stringWithFormat:@"%d.%d.field",v.index,k]];
                NSData *b=[NSData dataWithBytes:v.buf[k].contents length:v.buf[k].length];
                check([b writeToFile:path options:NSDataWritingWithoutOverwriting error:nullptr],"field dump");
            }
        }
        if(!live)logRow(@{@"type":@"reuse",@"index":@(v.index),@"fill":@(m.fill),@"keep":@(m.keep),@"movers":@(m.movers),@"mobileLights":@(m.mobileLights),@"discoverMs":@(v.discover),@"counts":counts});
        if(capture.length){
            if(linear){
                NSMutableData *raw=[NSMutableData dataWithLength:W*H*16];
                [v.linear getBytes:raw.mutableBytes bytesPerRow:W*16 fromRegion:MTLRegionMake2D(0,0,W,H) mipmapLevel:0];
                NSString *path=[capture stringByAppendingPathComponent:[NSString stringWithFormat:@"%d.rgba32f",v.index]];
                check([raw writeToFile:path options:NSDataWritingWithoutOverwriting error:nullptr],"linear write");
            }
            NSMutableData *bytes=[NSMutableData dataWithLength:W*H*4];
            [v.color getBytes:bytes.mutableBytes bytesPerRow:W*4 fromRegion:MTLRegionMake2D(0,0,W,H) mipmapLevel:0];
            NSString *path=[capture stringByAppendingPathComponent:[NSString stringWithFormat:@"%d.bgra",v.index]];
            check([bytes writeToFile:path options:NSDataWritingWithoutOverwriting error:nullptr],"capture write (existing file?)");
        }
        NSMutableDictionary *ed=[NSMutableDictionary dictionary];for(int k=0;k<5;k++)ed[keys[k]]=@(double(v.state.e[k]));
        if(frames)logRow(@{@"type":@"frame",@"input":@(v.input),@"packet":@(v.packet),@"prepMs":@(v.prep),@"encodeMs":@(v.encode),@"index":@(v.index),@"basis":basis(v.state.cam),@"edit":ed,@"start":@(v.start),@"submit":@(v.submit),@"done":@(v.done),@"gpuStart":@(v.cb.GPUStartTime),@"gpuEnd":@(v.cb.GPUEndTime),@"cpuMs":@(v.cpu),@"latencyMs":@(1000*(v.done-v.start))});
        v.cb=nil;
    };
    vector<int> ids(maxCount);
    dispatch_group_t shown=dispatch_group_create();
    while(!quit&&(!frames||submitted<frames)){@autoreleasepool{
        Slot &v=slots[submitted%depth];if(v.cb)drain(v);
        v.start=now();v.index=start+submitted;
        if(live){
            events(state,home,min(.1,v.start-prev));if(quit||!window.visible)break;prev=v.start;}
        v.packet=0;v.input=-1;
        if(!interactive){
            v.input=start+submitted%block;
            NSDictionary *x=poses[v.input];state.cam=camera(x[@"basis"]);
            v.packet=[x[@"packet"] intValue];check(v.packet>=0&&v.packet<packets.size(),"packet index");
            NSArray *ed=x[@"edit"];check(ed.count==5,"edit length");
            for(int k=0;k<5;k++){NSNumber *a=ed[k];check([a isKindOfClass:NSNumber.class]&&fabs(a.doubleValue)<=1,"edit");state.e[k]=a.floatValue;}
        }
        auto &p=packets[v.packet];auto &data=p.data;auto &layout=p.layout;
        int count=p.count,lights=p.lights,mirror=p.mirror,sites=int(p.owner.size());
        if(current!=v.packet){
            motion=Keys(data,count,lights);motion.enabled=!fresh;motion.audit=audit;current=v.packet;
        }
        v.buf[5]=p.owners;
        if(!submitted)first=v.start;
        v.state=state;Params &s=*(Params*)v.buf[0].contents;
        s.cam=state.cam;s.count=count;s.lights=lights;s.mirror=mirror;s.sites=int(sites);s.taps=taps;s.bounce=bounce;s.lon=lon;
        auto eval=[&](int i,int k){V a=data[i].v[0][k];for(int h=0;h<5;h++)a+=state.e[h]*data[i].v[h+1][k];return a;};
        s.ball=eval(0,0);s.F=eval(0,1);
        for(int i=0;i<2*lights;i++)s.panel[i]=eval(1+i/2,i%2);
        Face *fs=(Face*)v.buf[1].contents;
        for(int i=0;i<count;i++){int j=i+1+lights;fs[i]=layout[i];fs[i].ax=eval(j,0);fs[i].box=eval(j,1);fs[i].mat=eval(j,2);}
        double begin=now();motion.bind(s,fs);v.discover=1000*(now()-begin);
        if(motion.audit)memset(v.audit.contents,0,64);
        s.family=0;
        if(tier==13||tier==14||tier==16){
            // Choose a disjoint horizontal family by intercepted source potential.
            // The height factor discounts planes with little receiving space below.
            float floorY=1e6f,best=0;
            for(int i=0;i<count;i++)floorY=min(floorY,point(fs[i],false).y);
            for(int i=0;i<count;i++)if(fs[i].ax.x==1){
                int ids[16],n=0;float area=0,y=fs[i].ax.w;
                for(int j=0;j<count&&n<16;j++)if(j!=mirror&&fs[j].ax.x==1&&fs[j].ax.w==y){
                    V q=fs[j].box;bool disjoint=true;
                    for(int k=0;k<n;k++){V b=fs[ids[k]].box;if(q.x<b.z&&q.z>b.x&&q.y<b.w&&q.w>b.y)disjoint=false;}
                    if(disjoint){ids[n++]=j;area+=(q.z-q.x)*(q.w-q.y);}
                }
                if(n<3)continue;
                for(int l=0;l<lights;l++){
                    V a=s.panel[2*l],b=s.panel[2*l+1];if(a.y<=y)continue;
                    float score=area*(y-floorY)*a.w*b.w*(.2126f*b.x+.7152f*b.y+.0722f*b.z);
                    if(score<=best)continue;
                    best=score;s.key=l;s.plane=y;s.family=n;
                    for(int j=0;j<count;j++)fs[j].pad=0;
                    for(int k=0;k<n;k++){fs[ids[k]].pad=1;s.strips[k]=fs[ids[k]].box;}
                }
            }
        }
        s.water.x=fs[mirror].ax.w;s.nodes=0;
        if(taps){iota(ids.begin(),ids.begin()+count,0);build((Node*)v.buf[2].contents,s.nodes,fs,ids.data(),count);}
        double prepared=now();v.prep=1000*(prepared-v.start);
        id<CAMetalDrawable> drawable=nil;
        if(live){if(!CGSizeEqualToSize(layer.drawableSize,CGSizeMake(W,H)))layer.drawableSize=CGSizeMake(W,H);drawable=[layer nextDrawable];check(drawable&&drawable.texture.width==W&&drawable.texture.height==H,"native drawable");}
        auto cb=[queue commandBuffer];v.cb=cb;
#ifdef COMPETITOR
#define COMP_ENCODE
#include "../conventional/host.inc"
#undef COMP_ENCODE
#else
        if(tier){
            auto enc=[cb computeCommandEncoder];
            for(int k=0;k<7;k++)[enc setBuffer:v.buf[k] offset:0 atIndex:k];
            [enc setBuffer:v.buf[8] offset:0 atIndex:8];
            auto dispatch=[&](id<MTLComputePipelineState> p,int n){[enc setComputePipelineState:p];[enc dispatchThreads:MTLSizeMake(n,1,1) threadsPerThreadgroup:MTLSizeMake(64,1,1)];};
            [enc setBuffer:v.audit offset:0 atIndex:10];
            [enc setBuffer:changes offset:0 atIndex:11];
            [enc setBuffer:shadows offset:0 atIndex:9];
            dispatch(direct,int(sites));
            [enc setBuffer:donors offset:0 atIndex:11];
            [enc setBuffer:flights offset:0 atIndex:9];
            if(orders>1){
                [enc setBuffer:v.links offset:0 atIndex:12];
                [enc setBuffer:(orders%2?v.buf[4]:v.temp) offset:0 atIndex:4];
            }
            if(bounce)dispatch(exchange,int(2*sites));
            for(int k=2;k<=orders;k++){
                bool finalSide=(orders-k)%2==0;
                [enc setBuffer:(finalSide?v.temp:v.buf[4]) offset:0 atIndex:13];
                [enc setBuffer:(finalSide?v.buf[4]:v.temp) offset:0 atIndex:14];
                dispatch(onward,int(2*sites));
            }
            if(tier>=5&&tier<9)dispatch(bronze,2*lon*(1+lon/2));
            [enc endEncoding];
        }
        auto pass=[MTLRenderPassDescriptor renderPassDescriptor];auto col=pass.colorAttachments[0];col.texture=live?drawable.texture:v.color;col.loadAction=MTLLoadActionClear;col.clearColor=MTLClearColorMake(0,0,0,1);col.storeAction=MTLStoreActionStore;
        if(linear){auto c=pass.colorAttachments[1];c.texture=v.linear;c.loadAction=MTLLoadActionClear;c.clearColor=MTLClearColorMake(0,0,0,1);c.storeAction=MTLStoreActionStore;}
        pass.depthAttachment.texture=pass.stencilAttachment.texture=z;pass.depthAttachment.loadAction=pass.stencilAttachment.loadAction=MTLLoadActionClear;
        pass.depthAttachment.storeAction=pass.stencilAttachment.storeAction=MTLStoreActionDontCare;
        auto enc=[cb renderCommandEncoderWithDescriptor:pass];[enc setRenderPipelineState:pipeline];
        for(int k:{0,1,6})[enc setVertexBuffer:v.buf[k] offset:0 atIndex:k];
        for(int k:{0,1,2,4,8})[enc setFragmentBuffer:v.buf[k] offset:0 atIndex:k];
        [enc setStencilReferenceValue:1];
        auto draw=[&](int reflected,int kind,int first,int n){
            if(!n)return;simd_int2 m={reflected,kind};[enc setVertexBytes:&m length:sizeof m atIndex:7];
            [enc drawPrimitives:MTLPrimitiveTypeTriangle vertexStart:first*6 vertexCount:n*6];
        };
        for(int r=0;r<=(tier>=4);r++){
            [enc setViewport:MTLViewport{0,0,W,H,r?0.:.5,r?.49:1.}];[enc setDepthStencilState:r?fold:solid];
            draw(r,0,0,mirror);draw(r,0,mirror+1,count-mirror-1);draw(r,1,0,lon*lon/2);
            if(!r){[enc setDepthStencilState:water];draw(0,2,0,1);}
        }
        [enc endEncoding];
#endif
        if(live){
            if(frames){
                int index=v.index;dispatch_group_enter(shown);
                [drawable addPresentedHandler:^(id<MTLDrawable> d){
                    logRow(@{@"type":@"present",@"index":@(index),@"shown":@(d.presentedTime),@"callback":@(now())});
                    dispatch_group_leave(shown);
                }];
            }
            [cb presentDrawable:drawable];
        }
        Slot *slot=&v;[cb addCompletedHandler:^(id<MTLCommandBuffer>){slot->done=now();dispatch_semaphore_signal(slot->ready);}];
        v.submit=now();v.encode=1000*(v.submit-prepared);[cb commit];v.cpu=1000*(now()-v.start);submitted++;
    }}
    while(completed<submitted){@autoreleasepool{drain(slots[completed%depth]);}}
    if(live&&frames){
        double deadline=now()+2;
        while(dispatch_group_wait(shown,DISPATCH_TIME_NOW)&&now()<deadline)
            [[NSRunLoop currentRunLoop] runUntilDate:[NSDate dateWithTimeIntervalSinceNow:.005]];
    }
    struct rusage ru={};getrusage(RUSAGE_SELF,&ru);
    logRow(@{@"type":@"summary",@"drained":@(now()),@"completed":@(completed),@"seconds":@(last-first),@"fps":@(completed?completed/(last-first):0),@"allocatedBytes":@(dev.currentAllocatedSize),@"peakRSS":@(ru.ru_maxrss)});
}}
