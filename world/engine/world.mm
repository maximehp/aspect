#import <Cocoa/Cocoa.h>
#import <MetalKit/MetalKit.h>
#import <QuartzCore/CAMetalLayer.h>
#import <ImageIO/ImageIO.h>
#include <simd/simd.h>
#include <vector>
#include <map>
#include <chrono>
#include <algorithm>
#include <sys/resource.h>
using namespace simd;
#include "shared.h"
using Texture=id<MTLTexture>;
using Clock=std::chrono::steady_clock;
static auto epoch=Clock::now();
static double us(){return std::chrono::duration<double,std::micro>(Clock::now()-epoch).count();}
static void check(bool ok,NSString *what){
    if(ok)return;
#ifdef ASPECT_EMBEDDED
    @throw [NSException exceptionWithName:@"AspectError" reason:what userInfo:nil];
#else
    fprintf(stderr,"error: %s\n",what.UTF8String);exit(1);
#endif
}
static NSData *readFile(NSString *p){
    NSData *data=[NSData dataWithContentsOfFile:p options:NSDataReadingMappedIfSafe error:nil];
    check(data!=nil,p);return data;
}
static id json(NSString *p){
    NSError *e=nil;id obj=[NSJSONSerialization JSONObjectWithData:readFile(p) options:0 error:&e];
    check(obj!=nil,e.description);return obj;
}
static float number(id x){
    check([x isKindOfClass:NSNumber.class]&&std::isfinite([x floatValue]),@"expected finite number");return [x floatValue];
}
static int integer(id x){
    number(x);double d=[x doubleValue];check(d>=0&&d<=INT_MAX&&floor(d)==d,@"expected nonnegative index");return int(d);
}
static float4 vec(NSArray *x,int n=3){
    check([x isKindOfClass:NSArray.class]&&x.count==n,@"bad vector");
    return {number(x[0]),number(x[1]),number(x[2]),n==4?number(x[3]):0.f};
}
static float4 v4(float3 v){return {v.x,v.y,v.z,0};}
static NSString *join(NSString *dir,NSString *name){return [dir stringByAppendingPathComponent:name];}
static constexpr int W=3840,H=2160;
static constexpr MTLPixelFormat color=MTLPixelFormatBGRA8Unorm,depth=MTLPixelFormatDepth32Float,
    normalFormat=MTLPixelFormatRGBA16Float,albedo=MTLPixelFormatRGBA8Unorm;
struct Material {bool blend=false; Draw d{};Texture t,m,e,n;};
struct Chunk { int first,count; float3 lo,hi; };
struct Batch {
    int first,count,mat,obj;
    float3 lo=INFINITY+float3{},hi=-INFINITY+float3{};
    Draw d{};
    bool active=true,blend=false,skinned=false,refit=false;
    int turn=0;
    bool rayVisible() const {return active&&!blend;}
    float3 localLo=INFINITY+float3{},localHi=-INFINITY+float3{};
    std::vector<Chunk> chunks;
    float4x4 placement=matrix_identity_float4x4;
    float3x3 normals=matrix_identity_float3x3;
};
struct Edit {
    struct Object {float3 mesh{};float finish=0;};
    std::map<int,Object> changes;
    float3 camera{},lamp[MAX_LIGHTS]{};
    float yaw=0,pitch=0;
    int object=0,light=0;
    bool pause=true,quit=false;
};
static float3 rotate(float3 v,float3 axis,float angle){
    return v*cosf(angle)+cross(axis,v)*sinf(angle)+axis*dot(axis,v)*(1-cosf(angle));
}
static float3 turn(float3 v,float3 right,const Edit &ed){
    return rotate(rotate(v,right,ed.pitch),float3{0,1,0},ed.yaw);
}
#include "ellipses.h"
#include "turned.h"
#include "skin.h"
#include "visibility.h"
#include "cluster.h"
#include "hits.h"
#include "math_scene.h"
#include "shadow_mesh.h"
#include "optical.h"
#include "weighted.h"
#include "beams.h"
#include "glass_family.h"
struct Engine { GlassFamily family; float4 features{}; Hits hits;int gather=0;
    BeamPlan beams; ChartPlan charts; OpticalPlan optical; WeightedPlan weighted;
    Visibility rays; ShadowMesh binary; bool occlude=false,rayDirect=false,relay=false;
    id<MTLDevice> dev=MTLCreateSystemDefaultDevice();
    id<MTLCommandQueue> queue=[dev newCommandQueue];
    id<MTLLibrary> lib;
    id<MTLRenderPipelineState> camera[2][2],shadow[2],reflect[2];
    id<MTLComputePipelineState> collect,transfer,again;
    id<MTLDepthStencilState> test,transparentDepth;
    bool cameraOwner=false;
    bool mixedOpacity=false,contractLandings=false,hardwareLandings=false,ceilingLandings=false;
    Texture owners;
    id<MTLDepthStencilState> nearest;
    id<MTLRenderPipelineState> coverage[2];
    id<MTLRenderPipelineState> transparent[2][2];
    bool live=false,liveSpecialize=false,liveHard=false;
    // Static map dependencies survive dynamic factors and skinning.
    std::vector<bool> liveSimple;
    id<MTLRenderPipelineState> simpleCamera;
    unsigned simpleDraws=0;
    std::map<unsigned,Skin> skins;
    std::map<int,Palette> palettes;
    id<MTLComputePipelineState> deform;
    unsigned changedVertices=0,refits=0;
    std::vector<unsigned> order;
    std::vector<Draw> authored;
    id<MTLBuffer> vertices,indices,donors;
    Texture target,z,lightZ,lightC,lightN,fields[6],opticalAtlas,white;
    MTKTextureLoader *loader;
    NSMutableDictionary *cache=[NSMutableDictionary dictionary];
    std::vector<Material> materials;
    std::vector<Batch> batches;
    std::vector<int> objects;
    Frame a{};
    int S=512,capacity=0;bool layered=false,rayDonors=false,planeShadow=false;
    bool skipDark=false,packDark=false;
    id<MTLComputePipelineState> compact;
    bool rayMaps=false,queryMaps=false,queryLandings=false,orderedLandings=false,localLandings=false,windowLandings=false,alphaDirect=false,specializeCamera=false;
    id<MTLRenderPipelineState> turnEye,turnDepth;
    id<MTLRenderPipelineState> mapPipeline;
    // Tint and interactive roughness edits preserve both material factors.
    // Direct visibility rays remain independent of secondary camera rays.
    bool needsSecondary(const Draw &d) const {
        return occlude&&(!specializeCamera||d.mrc.x!=0||d.optics.x!=0);
    }
    bool sourceCoherent=false;int sourceMethod=0,sourceSeed=0;int emitterCount=0;bool emitterShared=false,emitterOpaque=false,aperture=false,classifyOnly=false;
    int surfaceBounce=0,returnPatch=0,returnControl=0,returnSeed=0;bool donorSky=false;
    int glassInterfaces=0;
    bool needsDepth() const {return planeShadow||(!rayDirect&&beams.side<0)||gather||(!rayDonors&&bounce);}
    static int lightCount(NSDictionary *pose){
        NSArray *lights=pose[@"lights"];
        if(!lights)return 2;
        check([lights isKindOfClass:NSArray.class]&&lights.count>=1&&lights.count<=MAX_LIGHTS,@"lights must contain 1–32 points");
        return int(lights.count);
    }
    int triangles=0,draws=0,submitted=0;
    bool prune=true,cluster=false,stages=false;
// policy begin
    int policy=0;id<MTLComputePipelineState> propose;
    bool policyTile()const{return (policy==1||policy==2||policy==7)&&emitterCount>=32;}
// policy end
    double stageGPU[3]{},stageWall[3]{};
    void boundary(id<MTLCommandBuffer> __strong &cb,int i,double &begin){
        if(!stages)return;
        [cb commit];[cb waitUntilCompleted];
        check(cb.status==MTLCommandBufferStatusCompleted,cb.error.description?:@"stage failure");
        stageGPU[i]=1000*(cb.GPUEndTime-cb.GPUStartTime);
        double now=us();stageWall[i]=(now-begin)/1000;begin=now;
        cb=[queue commandBuffer];
    }
// collective begin
#include "collective.h"
// collective end
    bool bounce=true,mayToggleBounce=true;
    Texture texture(MTLPixelFormat fmt,int w,int h,int layers=1,bool volume=false,bool shared=false){
        auto d=[MTLTextureDescriptor texture2DDescriptorWithPixelFormat:fmt width:w height:h mipmapped:NO];
        d.storageMode=shared?MTLStorageModeShared:MTLStorageModePrivate;
        d.usage=volume?(MTLTextureUsageShaderWrite|MTLTextureUsageShaderRead):(MTLTextureUsageRenderTarget|MTLTextureUsageShaderRead);
// collective begin
        if(arcs.mode&&arcs.mode!=4&&fmt==color&&shared)d.usage|=MTLTextureUsageShaderWrite;
// collective end
        if(volume){d.textureType=MTLTextureType3D;d.depth=layers;}
        else if(layers>1){d.textureType=MTLTextureType2DArray;d.arrayLength=layers;}
        Texture t=[dev newTextureWithDescriptor:d];check(t!=nil,@"texture allocation");return t;
    }
    Texture map(NSString *root,id path,bool srgb){
        if(!path||path==NSNull.null)return white;
        NSString *key=[NSString stringWithFormat:@"%d/%@",srgb,path];
        if(cache[key])return cache[key];
        NSError *err=nil;
        Texture t=[loader newTextureWithContentsOfURL:[NSURL fileURLWithPath:join(root,path)] options:@{
            MTKTextureLoaderOptionSRGB:@(srgb),MTKTextureLoaderOptionAllocateMipmaps:@YES,MTKTextureLoaderOptionGenerateMipmaps:@NO,
            MTKTextureLoaderOptionOrigin:MTKTextureLoaderOriginTopLeft
        } error:&err];
        check(t!=nil,[NSString stringWithFormat:@"%@ %@",path,err]);
        cache[key]=t;return t;
    }
    id<MTLRenderPipelineState> pipeline(NSString *name,bool eye,bool rsm,bool mask,bool secondary=false,bool blend=false,int law=0,bool simple=false){
        auto d=[MTLRenderPipelineDescriptor new];
        if((!eye&&layered)||(eye&&cameraOwner))d.inputPrimitiveTopology=MTLPrimitiveTopologyClassTriangle;
        d.vertexFunction=[lib newFunctionWithName:(!eye&&layered?@"projectLayers":@"project")];
        if([name hasPrefix:@"turn"])d.fragmentFunction=[lib newFunctionWithName:name];
        else if(eye||rsm||mask){
            auto constants=[MTLFunctionConstantValues new];
            [constants setConstantValue:&mask type:MTLDataTypeBool atIndex:0];
            if(eye&&live&&liveSpecialize)[constants setConstantValue:&simple type:MTLDataTypeBool atIndex:3];
            if(eye&&optical.effort)[constants setConstantValue:&law type:MTLDataTypeInt atIndex:2];
            if(eye&&occlude)[constants setConstantValue:&secondary type:MTLDataTypeBool atIndex:1];
            NSError *err=nil;
            d.fragmentFunction=[lib newFunctionWithName:name constantValues:constants error:&err];
            check(d.fragmentFunction!=nil,err.description);
        }
        d.depthAttachmentPixelFormat=depth;
        if(eye)d.colorAttachments[0].pixelFormat=live?albedo:color;
        if([name isEqual:@"cameraOwner"])d.colorAttachments[0].pixelFormat=MTLPixelFormatR32Uint;
        if(blend){
            auto c=d.colorAttachments[0];
            c.blendingEnabled=YES;
            c.sourceRGBBlendFactor=MTLBlendFactorSourceAlpha;
            c.sourceAlphaBlendFactor=MTLBlendFactorOne;
            c.destinationRGBBlendFactor=c.destinationAlphaBlendFactor=MTLBlendFactorOneMinusSourceAlpha;
        }
        if(rsm){d.colorAttachments[0].pixelFormat=albedo;d.colorAttachments[1].pixelFormat=normalFormat;}
        NSError *e=nil;auto p=[dev newRenderPipelineStateWithDescriptor:d error:&e];check(p!=nil,e.description);return p;
    }
    id<MTLComputePipelineState> compute(NSString *name){
        NSError *e=nil;auto p=[dev newComputePipelineStateWithFunction:[lib newFunctionWithName:name] error:&e];
        check(p!=nil,e.description);return p;
    }
    void init(NSString *source,NSString *scene){
        check(dev&&queue,@"Metal required");
        NSError *err=nil;
        NSString *(^read)(NSString *)=^NSString *(NSString *p){return [[NSString alloc]initWithData:readFile(join(source,p)) encoding:NSUTF8StringEncoding];};
        NSDictionary *s=json(scene);
        id mode=s[@"instances"];
        check(!mode||CFGetTypeID((__bridge CFTypeRef)mode)==CFBooleanGetTypeID(),@"instances must be a boolean");
        bool placed=hits.placed=[mode boolValue];
        check(!placed||!cluster,@"cluster sorting requires a flat packet");
        NSString *shader=[read(@"world.metal") stringByReplacingOccurrencesOfString:@"#include \"shared.h\"" withString:read(@"shared.h")];
        shader=[shader stringByReplacingOccurrencesOfString:@"#include \"visible.metal\"" withString:read(@"visible.metal")];
        if(rayMaps||alphaDirect){
            shader=[shader stringByReplacingOccurrencesOfString:@"#include \"raymaps.metal\"" withString:[NSString stringWithFormat:@"%@\n%@",read(@"masked.metal"),read(@"raymaps.metal")]];
            shader=[@"#define MAP_QUERIES 1\n" stringByAppendingString:shader];
        }
        check(!live||placed,@"live scenes require instances:true");
        if(live)shader=[shader stringByReplacingOccurrencesOfString:@"#include \"aspect_skin.metal\"" withString:read(@"aspect_skin.metal")];
        if(live&&liveSpecialize)shader=[@"#define LIVE_SPECIALIZE 1\n" stringByAppendingString:shader];
        if(liveHard)shader=[@"#define LIVE_HARD 1\n" stringByAppendingString:shader];
        if(live)shader=[@"#define LIVE 1\n" stringByAppendingString:shader];
        bool turns=[s[@"turns"] count]>0;
        if(binary.mode){
            check(!placed&&!live&&!turns&&!s[@"ellipses"]&&beams.side==0&&!emitterCount&&(!surfaceBounce||binary.mode==3),
                  @"binary geometry requires flat point hard rays. Surface return supports only static opaque specialization");
            if(surfaceBounce)shader=[@"#define OPAQUE_DONORS 1\n" stringByAppendingString:shader];
            shader=[@"#define BINARY_MESH 1\n" stringByAppendingString:shader];
        }
        if(!live){
            bool projected=false;
            for(NSDictionary *m in s[@"materials"])if(m[@"triplanar"]){
                projected=true;
                check(beams.side<0||number(m[@"cutoff"])<0,
                      @"packet hard rays cannot preserve triplanar cutout coverage. Supply UV coverage or a supported live material");
            }
            if(projected)fprintf(stderr,"warning: triplanar projection is live-only. Packet rendering uses mesh UVs.\n");
        }
        if(cameraOwner){
            check((live||!placed)&&!turns,@"camera owner requires flat or live geometry");
            if(live)for(NSDictionary *m in s[@"materials"])
                check(!m[@"triplanar"]||[m[@"cutoff"] floatValue]<0,@"disable camera owner for triplanar cutouts");
            shader=[@"#define CAMERA_OWNER 1\n" stringByAppendingString:shader];
        }
        bool turnLeaves=turns&&[s[@"turnLeaves"] boolValue];
        if(turns){
            check(beams.side<=0&&!windowLandings&&!live&&!placed&&!cluster&&!charts.effort&&!weighted.mode&&optical.effort<=1&&
                  queryLandings&&!orderedLandings&&![s[@"firstLandings"] boolValue]&&layered&&rayDonors&&
                  !rayMaps&&!rayDirect&&!planeShadow&&!gather&&!relay&&!a.traceReturn,
                  @"turns require mixed primitive query landings, ray donors and ordinary or O1 shading");
            for(NSString *name in @[@"turned",@"turned_query",@"turned_shade"]){
                NSString *file=[name stringByAppendingString:@".metal"];
                shader=[shader stringByReplacingOccurrencesOfString:[NSString stringWithFormat:@"#include \"%@\"",file] withString:read(file)];
            }
            shader=[@"#define TURNS 1\n" stringByAppendingString:shader];
            if(turnLeaves)shader=[@"#define TURN_LEAVES 1\n" stringByAppendingString:shader];
        }
        bool ellipses=s[@"ellipses"]!=nil;
        if(ellipses){
            check(!live&&!gather&&!relay&&!a.traceReturn&&(!rayDirect||alphaDirect),
                  @"ellipses require static packets, cutout-aware visibility and --alpha-rays with --ray-direct");
            shader=[@"#define ELLIPSES 1\n" stringByAppendingString:shader];
        }
        if(family.plain)shader=[@"#define GLASS_PLAIN 1\n" stringByAppendingString:shader];
        if(family.width){
            check(cameraOwner,@"glass family needs --camera-owner");
            shader=[shader stringByReplacingOccurrencesOfString:@"#include \"glass_family.metal\"" withString:read(@"glass_family.metal")];
            shader=[[NSString stringWithFormat:@"#define GLASS_FAMILY %d\n",family.width] stringByAppendingString:shader];
            if(family.only)shader=[@"#define GLASS_ESCAPE_ONLY 1\n" stringByAppendingString:shader];
            if(family.escape)shader=[@"#define GLASS_ESCAPE 1\n" stringByAppendingString:shader];
            if(family.packed)shader=[@"#define GLASS_PACKED 1\n" stringByAppendingString:shader];
            if(family.audit)shader=[@"#define FAMILY_AUDIT 1\n" stringByAppendingString:shader];
        }
        if(glassInterfaces){
            check(!live&&!placed&&!turns&&!s[@"ellipses"]&&beams.side==0&&!binary.mode&&
                  ((orderedLandings&&(!windowLandings||ceilingLandings)&&!mixedOpacity)||hardwareLandings),
                  @"glass interfaces require ordered or explicit native hard contacts on flat triangle packets");
            shader=[[NSString stringWithFormat:@"#define GLASS_INTERFACES %d\n",glassInterfaces] stringByAppendingString:shader];
            printf("glass_interfaces=%d air-separated smooth transmission, primary reflection and TIR only\n",glassInterfaces);
        }
        if(emitterCount){
            check(beams.side==0&&!placed&&!live&&!turns&&!ellipses&&!beams.batch&&!weighted.mode,
                  @"sphere sources require flat hard rays without point-source bounds");
            shader=[shader stringByReplacingOccurrencesOfString:@"#include \"finite.metal\"" withString:read(@"finite.metal")];
            if(emitterOpaque){
                for(NSDictionary *m in s[@"materials"])check(number(m[@"cutoff"])<0,@"--emitter-opaque rejects cutouts");
                check(!emitterShared,@"choose one hardware schedule");
                shader=[@"#define EMITTER_OPAQUE 1\n" stringByAppendingString:shader];
            }
            if(sourceMethod){
                check(emitterOpaque&&!classifyOnly&&!beams.audit&&(sourceMethod==13||sourceMethod==16||sourceMethod>=20)==aperture,
                      @"source experiments require opaque spheres, aperture for 13, 16 and domain methods, no audit");
                shader=[shader stringByReplacingOccurrencesOfString:@"#include \"source.metal\"" withString:read(@"source.metal")];
                shader=[shader stringByReplacingOccurrencesOfString:@"#include \"source_controls.metal\"" withString:read(@"source_controls.metal")];
                shader=[shader stringByReplacingOccurrencesOfString:@"#include \"source_partial.metal\"" withString:read(@"source_partial.metal")];
                shader=[[NSString stringWithFormat:@"#define SOURCE_METHOD %d\n#define SOURCE_SEED %du\n",sourceMethod,sourceSeed] stringByAppendingString:shader];
                shader=[shader stringByReplacingOccurrencesOfString:@"#include \"domain.metal\"" withString:read(@"domain.metal")];
                shader=[shader stringByReplacingOccurrencesOfString:@"#include \"domain_tile.metal\"" withString:read(@"domain_tile.metal")];
                shader=[shader stringByReplacingOccurrencesOfString:@"#include \"occupied.metal\"" withString:read(@"occupied.metal")];
                shader=[shader stringByReplacingOccurrencesOfString:@"#include \"contour.metal\"" withString:read(@"contour.metal")];
                shader=[shader stringByReplacingOccurrencesOfString:@"#include \"persistent.metal\"" withString:read(@"persistent.metal")];
                // Only static packet multipliers prove that the enabled
                // feature cannot read another surface. Any potential
                // consumer keeps the complete physical bank, even offscreen.
                if(sourceMethod>=44){
                    bool needed=(surfaceBounce&&(bounce||mayToggleBounce))||gather||glassInterfaces;
                    for(NSDictionary *m in s[@"materials"]){
                        needed|=features.x!=0&&number(m[@"metallic"])!=0;
                        needed|=features.z!=0&&number(m[@"transmission"]?:@0)!=0;
                    }
                    beams.domain.primaryOnly=!needed;
                    printf("primary_laws_only=%d\n",int(!needed));
                }
                if(beams.domain.primaryOnly)shader=[@"#define PRIMARY_LAWS 1\n" stringByAppendingString:shader];
                if(sourceCoherent){
                    shader=[@"#define SOURCE_COHERENT 1\n" stringByAppendingString:shader];
                    printf("source_coherent=1\n");
                }
                printf("source_method=%d source_seed=%d\n",sourceMethod,sourceSeed);
            }
            if(classifyOnly){
                check(aperture&&!beams.audit,@"--emitter-classify requires aperture without audit");
                shader=[@"#define AP_CLASSIFY 1\n" stringByAppendingString:shader];
            }
            printf("aperture_width=%d\n",aperture&&sourceMethod<20?(beams.serialAperture?1:32):0);
            printf("emitter_classify=%d\n",classifyOnly);
            beams.aperture=aperture;
            if(aperture){
                check(!emitterShared,@"choose one aperture proof");
                shader=[shader stringByReplacingOccurrencesOfString:@"#include \"aperture.metal\"" withString:read(@"aperture.metal")];
                shader=[[NSString stringWithFormat:@"#define AP_SIDE %d\n#define AP_LIMIT %d\n#define AP_TILES %d\n",
                    beams.apertureSide,beams.apertureLimit,capacity*6*beams.apertureSide*beams.apertureSide] stringByAppendingString:shader];
            }
            printf("emitter_opaque=%d aperture=%d\n",emitterOpaque,aperture);
            // Compile the unit disk spiral once. Radius and direction stay dynamic.
            NSMutableString *rule=[NSMutableString stringWithFormat:@"#define EMITTER_COUNT %d\n%@constant float3 emitterRule[%d]={\n",emitterCount,emitterShared?@"#define EMITTER_SHARED 1\n":@"",emitterCount];
            for(int i=0;i<emitterCount;i++){
                double phi=2*M_PI*(i+.5)*.6180339887498948482;
                [rule appendFormat:@"float3(%.10ef,%.10ef,%.10ef),\n",(i+.5)/emitterCount,cos(phi),sin(phi)];
            }
            [rule appendString:@"};\n"];
            if(sourceMethod==33){
                // Same spiral sites, visited in Morton order only on overflow.
                std::vector<std::pair<unsigned,unsigned>> rank;
                for(int i=0;i<emitterCount;i++){
                    double phi=2*M_PI*(i+.5)*.6180339887498948482;
                    double r=sqrt((i+.5)/emitterCount);
                    unsigned x=(1+r*cos(phi))*32768,y=(1+r*sin(phi))*32768,z=0;
                    for(int j=0;j<16;j++)z|=((x>>j&1)+2*(y>>j&1))<<(2*j);
                    rank.push_back({z,i});
                }
                std::sort(rank.begin(),rank.end());
                [rule appendString:@"constant uint rimOrder[EMITTER_COUNT]={"];
                for(auto t:rank)[rule appendFormat:@"%u,",t.second];
                [rule appendString:@"};\n"];
            }
            shader=[rule stringByAppendingString:shader];
            printf("sphere_samples=%d shared_blocker=%d first_bounce_samples=%d\n",emitterCount,emitterShared,surfaceBounce);
        }
        if(surfaceBounce){
            check(beams.side>=0&&(bounce||emitterCount)&&!placed&&!live&&!turns&&!ellipses&&!weighted.mode&&
                  !beams.batch&&(!beams.audit||emitterCount)&&!skipDark&&!packDark&&!optical.counts,
                  @"--surface-bounce requires flat hard rays, active return and no field diagnostics");
            shader=[[NSString stringWithFormat:@"#define SURFACE_BOUNCE %d\n",surfaceBounce] stringByAppendingString:shader];
            if(returnControl){
                shader=[shader stringByReplacingOccurrencesOfString:@"#include \"conditional.metal\"" withString:read(@"conditional.metal")];
                shader=[[NSString stringWithFormat:@"#define RETURN_CONTROL %d\n#define RETURN_SEED %du\n",returnControl,returnSeed] stringByAppendingString:shader];
                printf("return_control=%d return_seed=%d\n",returnControl,returnSeed);
            }
            if(returnPatch){
                shader=[shader stringByReplacingOccurrencesOfString:@"#include \"family.metal\"" withString:read(@"family.metal")];
                shader=[[NSString stringWithFormat:@"#define RETURN_PATCH %d\n",returnPatch] stringByAppendingString:shader];
                printf("return_patch=%d approximate primary quad, ordinary secondary\n",returnPatch);
            }
            if(donorSky)shader=[@"#define DONOR_SKY 1\n" stringByAppendingString:shader];
            printf("surface_bounce=%d donor_sky=%d\n",surfaceBounce,donorSky);
        }
        if(skipDark)shader=[@"#define SKIP_DARK 1\n" stringByAppendingString:shader];
        if(packDark)shader=[@"#define PACK_DARK 1\n" stringByAppendingString:shader];
        if(placed)shader=[@"#define PLACED 1\n" stringByAppendingString:shader];
        if(queryLandings)shader=[@"#define QUERY_LANDINGS 1\n" stringByAppendingString:shader];
        if(orderedLandings)shader=[@"#define ORDERED_LANDINGS 1\n" stringByAppendingString:shader];
        if(ceilingLandings)shader=[@"#define CEILING_LANDINGS 1\n" stringByAppendingString:shader];
        if(windowLandings)shader=[@"#define WINDOW_LANDINGS 1\n" stringByAppendingString:shader];
        if(localLandings)shader=[@"#define LOCAL_LANDINGS 1\n" stringByAppendingString:shader];
        if(mixedOpacity)shader=[@"#define MIXED_OPACITY 1\n" stringByAppendingString:shader];
        if(hardwareLandings)shader=[@"#define HARDWARE_LANDINGS 1\n" stringByAppendingString:shader];
        if(contractLandings)shader=[@"#define CONTRACT_LANDINGS 1\n" stringByAppendingString:shader];
        bool firstLandings=!hardwareLandings&&!orderedLandings&&[s[@"firstLandings"] boolValue];
        if(firstLandings){
            check(queryLandings&&!placed&&!rayDirect&&!rayMaps&&!live&&!gather&&!relay&&!a.traceReturn,
                  @"firstLandings requires flat packets, layered shadows and --query-landings");
            shader=[@"#define FIRST_LANDINGS 1\n" stringByAppendingString:shader];
        }
        if(queryMaps)shader=[@"#define QUERY_MAPS 1\n" stringByAppendingString:shader];
        if(alphaDirect)shader=[@"#define ALPHA_DIRECT 1\n" stringByAppendingString:shader];
        if(!occlude)shader=[@"#define RASTER_ONLY 1\n" stringByAppendingString:shader];
        shader=[@"#define VISIBLE 1\n" stringByAppendingString:shader];
        if(planeShadow)shader=[@"#define PLANE_SHADOW 1\n" stringByAppendingString:shader];
        if(rayDirect){
            check(dev.supportsRaytracingFromRender,@"fragment ray queries unavailable");
            shader=[@"#define RAY_DIRECT 1\n" stringByAppendingString:shader];
        }
        if(optical.effort){
            check(!live&&!rayDirect&&!planeShadow&&!gather&&!relay&&!a.traceReturn,@"optical compilation requires ordinary packet point maps and six diffuse fields");
            if(optical.atlas){
                shader=[shader stringByReplacingOccurrencesOfString:@"#include \"budget.metal\"" withString:read(@"budget.metal")];
                shader=[@"#define OPT_ATLAS 1\n" stringByAppendingString:shader];
            }
            shader=[optical.prefix() stringByAppendingString:shader];
        }
        if(weighted.mode){
            NSString *prefix=[NSString stringWithFormat:@"#define WEIGHTED %d\n#define ANGULAR_SIDE %d\n%@",
                weighted.mode,weighted.side,weighted.count?@"#define WEIGHTED_COUNTS 1\n":@""];
            if(weighted.any)prefix=[@"#define WEIGHTED_ANY 1\n" stringByAppendingString:prefix];
            if(weighted.waves)prefix=[@"#define WEIGHTED_WAVES 1\n" stringByAppendingString:prefix];
            if(weighted.receiver)prefix=[@"#define RECEIVER_LINKS 1\n" stringByAppendingString:prefix];
            if(weighted.links)prefix=[@"#define WEIGHTED_LINKS 1\n" stringByAppendingString:prefix];
            shader=[prefix stringByAppendingString:[shader stringByReplacingOccurrencesOfString:@"#define GRID 32"
                          withString:[NSString stringWithFormat:@"#define GRID %d",weighted.res]]];
        }
        if(beams.side>=0){
            check(dev.supportsRaytracingFromRender,@"hard rays require hardware traversal from render shaders");
            check(!live&&(!placed||!beams.side)&&optical.effort==1&&rayDonors&&!rayMaps&&!charts.effort&&!weighted.mode&&occlude,@"hard visibility requires compatible packet specialization and ray donors; collective bounds require flat triangles");
            check(!turns||(!beams.batch&&!beams.audit&&!mixedOpacity&&!contractLandings),@"unsupported solid diagnostic or traversal policy");
            NSString *prefix=[NSString stringWithFormat:@"#define BEAM_SIDE %d\n%@",beams.side,beams.audit?@"#define BEAM_CHECK 1\n":@""];
            if(beams.scalar)prefix=[@"#define BEAM_SCALAR 1\n" stringByAppendingString:prefix];
            if(beams.single)prefix=[@"#define BEAM_SINGLE 1\n" stringByAppendingString:prefix];
            if(beams.batch)prefix=[@"#define BEAM_BATCH 1\n" stringByAppendingString:prefix];
            if(beams.residual)prefix=[@"#define BEAM_RESIDUAL 1\n" stringByAppendingString:prefix];
            if(beams.witness)prefix=[@"#define BEAM_WITNESS 1\n" stringByAppendingString:prefix];
            shader=[prefix stringByAppendingString:[shader stringByReplacingOccurrencesOfString:@"#include \"beams.metal\"" withString:read(@"beams.metal")]];
        }
// collective begin
// policy begin
        if(policy){
            check(emitterCount&&cameraOwner&&sourceMethod==36,@"optical policy requires owned 36");
            shader=[shader stringByReplacingOccurrencesOfString:@"#include \"policy.metal\"" withString:read(@"policy.metal")];
            shader=[[NSString stringWithFormat:@"#define OPTICAL_POLICY %d\n#define POLICY_TILE %d\n",policy,policyTile()] stringByAppendingString:shader];
            arcs.clear=1; // exposes the coefficient enclosure and primary-reader flag
            printf("optical_policy=%d\n",policy);
        }
// policy end
        if(arcs.mode||arcs.clear){
            check(emitterCount&&cameraOwner&&(sourceMethod==36||sourceMethod==44||sourceMethod==46),
                  @"collective integration requires opaque coverage and emitter method 36, 44 or 46");
            shader=[shader stringByReplacingOccurrencesOfString:@"#include \"collective.metal\"" withString:read(@"collective.metal")];
            if(arcs.clear)shader=[[NSString stringWithFormat:@"#define ARC_CLEAR %d\n",arcs.clear] stringByAppendingString:shader];
            printf("arc_clear=%d\n",arcs.clear);
            if(arcs.mode)shader=[[NSString stringWithFormat:@"#define ARC_MODE %d\n#define ARC_LIMIT %du\n#define ARC_RINGS %du\n",
                     arcs.mode,arcs.limit,arcs.rings] stringByAppendingString:shader];
        }
// collective end
        lib=[dev newLibraryWithSource:shader options:nil error:&err];check(lib!=nil,err.description);
// collective begin
        if(arcs.mode&&arcs.mode!=4)prepareArcs();
// collective end
        if(beams.side>=0){
            if(beams.batch){beams.endpoints=compute(@"beamEndpoints");beams.query=compute(@"beamBatch");}
            if(beams.side){beams.build=compute(@"beamBuild");check(beams.witness||beams.build.threadExecutionWidth==32,@"beam span compilation needs 32 lanes");}
            beams.atlas=[dev newBufferWithLength:std::max(4,capacity*6*beams.side*beams.side*(beams.witness?(beams.residual?64:4):20)) options:MTLResourceStorageModePrivate];
            check(beams.atlas!=nil,@"beam buffer");
            if(beams.audit){
                beams.counts=[dev newBufferWithLength:beams.counterCount*4 options:MTLResourceStorageModeShared];
                check(beams.counts!=nil,@"beam counters");
            }
        }
        for(int i=0;i<2;i++){
            shadow[i]=pipeline(@"depthOnly",false,false,i);
            reflect[i]=pipeline(@"reflectMap",false,true,i);
        }
        if(turns){turnEye=pipeline(@"turnEye",true,false,false);turnDepth=pipeline(@"turnShadow",false,false,false);}
        if(rayMaps){
            auto d=[MTLRenderPipelineDescriptor new];
            d.inputPrimitiveTopology=MTLPrimitiveTopologyClassTriangle;
            d.vertexFunction=[lib newFunctionWithName:@"mapTriangle"];
            d.fragmentFunction=[lib newFunctionWithName:@"mapDepth"];
            d.depthAttachmentPixelFormat=depth;
            mapPipeline=[dev newRenderPipelineStateWithDescriptor:d error:&err];
            check(mapPipeline!=nil,err.description);
        }
        collect=compute(rayDonors?@"traceDonors":@"collect");transfer=compute(a.traceReturn?@"visibleTransfer":@"transfer");if(gather)hits.gather=compute(@"gatherIncident");
        if(packDark)compact=compute(@"packLit");
        if(weighted.mode){
            weighted.prepare(dev);
            if(weighted.waves)weighted.trace=compute(@"angularWaves");
            weighted.evaluate=compute(@"weightedIncident");
            check(weighted.evaluate.threadExecutionWidth==32,@"weighted kernel requires 32 lanes");
        }
        if(relay)again=compute(@"relay");
        auto ds=[MTLDepthStencilDescriptor new];ds.depthCompareFunction=MTLCompareFunctionGreater;ds.depthWriteEnabled=YES;
        test=[dev newDepthStencilStateWithDescriptor:ds];
        ds.depthWriteEnabled=NO;transparentDepth=[dev newDepthStencilStateWithDescriptor:ds];
#ifndef ASPECT_EMBEDDED
        target=texture(live?albedo:color,W,H,1,false,true);
#endif
        z=texture(depth,W,H);
        if(cameraOwner){
            owners=texture(MTLPixelFormatR32Uint,W,H);
            ds.depthCompareFunction=MTLCompareFunctionEqual;
            nearest=[dev newDepthStencilStateWithDescriptor:ds];
            for(int m=0;m<2;m++)coverage[m]=pipeline(@"cameraOwner",true,false,m);
        }
        // B can toggle bounce during playback. Reserve the map attachments
        // whenever that could require them. A tiny unused depth array keeps
        // the fragment binding valid on the all-ray branch.
        lightZ=((rayDirect||beams.side>=0)&&!planeShadow&&rayDonors&&!gather)?texture(depth,1,1,2):texture(depth,S,S,6*capacity);
        if(!rayMaps&&!rayDonors&&gather!=3){
            lightC=texture(albedo,S,S,6*capacity);lightN=texture(normalFormat,S,S,6*capacity);
        }
        int dim=weighted.mode?weighted.res:GRID;
        if(optical.atlas)opticalAtlas=texture(normalFormat,dim,dim,8*dim,true);
        for(auto &t:fields)t=texture(normalFormat,dim,dim,dim,true,weighted.count);
        donors=[dev newBufferWithLength:capacity*PER_LIGHT*sizeof(Donor) options:MTLResourceStorageModePrivate];
        white=texture(albedo,1,1,1,false,true);uint32_t one=~0u;
        [white replaceRegion:MTLRegionMake2D(0,0,1,1) mipmapLevel:0 withBytes:&one bytesPerRow:4];
        loader=[[MTKTextureLoader alloc]initWithDevice:dev];
        NSString *root=scene.stringByDeletingLastPathComponent;
        bool mesh=(!ellipses&&!turns)||[s[@"draws"] count]||s[@"vertices"]||s[@"indices"];
        NSData *v=mesh?readFile(join(root,s[@"vertices"]?:@"vertices.bin")):nil;
        NSData *ix=mesh?readFile(join(root,s[@"indices"]?:@"indices.bin")):nil;
        NSMutableDictionary *inner=nil;
        if(ellipses){
            inner=[NSMutableDictionary dictionary];
            s=appendEllipses(s,v,ix,inner);
        }
        std::vector<float4> radial;
        std::map<int,int> radialOffset;
        if(turns)s=appendTurns(s,v,ix,radial,radialOffset);
        check(v.length&&!(v.length%32)&&ix.length&&!(ix.length%4),@"invalid buffer sizes");
        auto xyz=(const float*)v.bytes;auto ids=(const uint32_t*)ix.bytes;
        for(size_t i=0;i<v.length/4;i++)check(std::isfinite(xyz[i]),@"nonfinite vertex");
        for(size_t i=0;i<v.length/32;i++){
            const float *p=xyz+8*i;check(p[3]*p[3]+p[4]*p[4]+p[5]*p[5]>1e-12f,@"zero normalFormat");
        }
        for(size_t i=0;i<ix.length/4;i++)check(ids[i]<v.length/32,@"index outside vertices");
        vertices=[dev newBufferWithLength:v.length+sizeof(float4)*radial.size() options:MTLResourceStorageModeShared];
        check(vertices!=nil,@"vertex allocation");
        memcpy(vertices.contents,v.bytes,v.length);
        if(turns){
            check(v.length/16+radial.size()<16777214,@"radial address limit");
            memcpy((char*)vertices.contents+v.length,radial.data(),sizeof(float4)*radial.size());
        }
        indices=[dev newBufferWithBytes:ix.bytes length:ix.length options:MTLResourceStorageModeShared];
        check(vertices&&indices&&donors&&test,@"Metal resources");
        for(NSDictionary *m in s[@"materials"]){
            Material b;b.d.base=vec(m[@"base"],4);
            b.d.mrc={number(m[@"metallic"]),number(m[@"roughness"]),number(m[@"cutoff"]),0};
            if(ellipses)b.d.mrc.w=number(inner[@(materials.size())]?:@(-1));
            b.d.backlight=m[@"backlight"]?vec(m[@"backlight"]):float4{};
            b.d.emission=m[@"emissive"]?vec(m[@"emissive"]):float4{};
            b.t=map(root,m[@"texture"],true);b.m=map(root,m[@"mrTexture"],false);b.e=map(root,m[@"emissiveTexture"],true);
            b.n=map(root,m[@"normal"],false);
            b.d.optics={number(m[@"transmission"]?:@0),number(m[@"ior"]?:@1.5),number(m[@"normalScale"]?:@1),float(b.n!=white)};
            check(b.d.optics.x>=0&&b.d.optics.x<=1&&b.d.optics.y>=1,@"invalid transmission or IOR");
            if((rayMaps||alphaDirect||beams.side>=0)&&b.d.mrc.z>=0)features.w=1;
            bool mask=b.d.mrc.z>=0,secondary=needsSecondary(b.d);
            if(!camera[mask][secondary])camera[mask][secondary]=pipeline(@"shade",true,false,mask,secondary);
            b.blend=live&&[m[@"blend"] boolValue];
            if(live){
                b.d.mappingOffset.w=[m[@"ao"] boolValue];b.d.offset.w=b.blend;b.d.emission.w=[m[@"unlit"] boolValue];
                if(NSDictionary *t=m[@"triplanar"]){
                    b.d.mappingScale=vec(t[@"scale"]);
                    b.d.mappingOffset.xyz=vec(t[@"offset"]).xyz;
                    b.d.mappingScale.w=number(t[@"sharpness"]);
                    check(b.d.mappingScale.w>0,@"invalid triplanar exponent");
                }
                auto &table=b.blend?transparent:camera;
                for(int k=0;k<2;k++)if(!table[mask][k])table[mask][k]=pipeline(@"shade",true,false,mask,k,b.blend);
                bool simple=liveSpecialize&&!mask&&!b.blend&&!b.d.mappingScale.w&&!b.d.optics.x&&
                    b.m==white&&b.e==white&&b.n==white;
                liveSimple.push_back(simple);
                if(simple&&!simpleCamera)simpleCamera=pipeline(@"shade",true,false,false,false,false,0,true);
                authored.push_back(b.d);
            }
            materials.push_back(b);
        }
        NSData *weights=nil;
        std::vector<int> owners;
        for(NSDictionary *d in s[@"draws"]){
            Batch b{integer(d[@"first"]),integer(d[@"count"]),integer(d[@"material"]),integer(d[@"object"])};
            check(b.count&&b.count%3==0&&size_t(b.first)+b.count<=ix.length/4&&size_t(b.mat)<materials.size(),@"bad draw");
            if(auto it=radialOffset.find(int(batches.size()));it!=radialOffset.end()){
                const auto &m=materials[b.mat];
                check(m.d.mrc.z<0&&m.d.optics.x==0&&length(m.d.backlight.xyz)==0&&
                      m.n==white&&m.m==white&&m.e==white,@"unsupported radial material");
                b.turn=-2-int(v.length/16)-it->second;
            }
            if(d[@"skin_offset"]){
                check(live,@"skinning requires live frames");
                if(!weights){
                    weights=readFile(join(root,@"weights.bin"));
                    owners.resize(v.length/32,-1);
                    deform=compute(@"aspect_deform");
                }
                unsigned idn=batches.size();
                auto &skin=skins[idn];
                skin.init(dev,d,v,weights,ids+b.first);
                for(unsigned j=skin.start;j<skin.start+skin.count;j++){
                    check(owners[j]<0,@"overlapping skin storage");owners[j]=int(idn);
                }
                b.skinned=true;
            }
            if(NSArray *rows=d[@"affine"]){
                check(placed&&[rows isKindOfClass:NSArray.class]&&rows.count==3,@"expected three affine rows in instances packet");
                b.placement=transpose(float4x4{vec(rows[0],4),vec(rows[1],4),vec(rows[2],4),float4{0,0,0,1}});
                auto &c=b.placement.columns;
                float3x3 basis={c[0].xyz,c[1].xyz,c[2].xyz};
                check(isfinite(determinant(basis))&&determinant(basis)!=0,@"singular instance");
                b.normals=transpose(inverse(basis));
                for(auto n:b.normals.columns)check(std::isfinite(length(n)),@"invalid instance normal matrix");
            }
            for(size_t j=b.first;j<size_t(b.first)+b.count;j++){
                if((j-b.first)%3072==0)b.chunks.push_back({int(j),0,INFINITY+float3{},-INFINITY+float3{}});
                auto p=xyz+size_t(ids[j])*8;float3 pt={p[0],p[1],p[2]};
                if(live){b.localLo=min(b.localLo,pt);b.localHi=max(b.localHi,pt);}
                if(placed){
                    pt=(b.placement*float4{p[0],p[1],p[2],1}).xyz;
                    check(std::isfinite(pt.x)&&std::isfinite(pt.y)&&std::isfinite(pt.z),@"nonfinite placement");
                }
                b.lo=min(b.lo,pt);b.hi=max(b.hi,pt);
                auto &chunk=b.chunks.back();chunk.count++;chunk.lo=min(chunk.lo,pt);chunk.hi=max(chunk.hi,pt);
            }
            // The immutable mask class is needed while building acceleration, before pose zero.
            b.d=materials[b.mat].d;
            b.blend=materials[b.mat].blend;
            order.push_back(unsigned(batches.size()));
            triangles+=b.count/3;batches.push_back(b);
            if(std::find(objects.begin(),objects.end(),b.obj)==objects.end())objects.push_back(b.obj);
        }
        if(weights)for(unsigned i=0;i<batches.size();i++){
            auto &b=batches[i];
            for(int j=0;j<b.count;j++){
                int owner=owners[ids[b.first+j]];
                check(owner<0||owner==int(i),@"shared animated vertex");
            }
        }
        auto mip=[queue commandBuffer];auto enc=[mip blitCommandEncoder];
        for(Texture t in cache.allValues)if(t.mipmapLevelCount>1)[enc generateMipmapsForTexture:t];
        [enc endEncoding];[mip commit];[mip waitUntilCompleted];
        check(mip.status==MTLCommandBufferStatusCompleted,mip.error.description?:@"mip generation");
        check(!batches.empty(),@"no draws");std::sort(objects.begin(),objects.end());
        if(cluster){indices=clustered(dev,xyz,ids,batches);check(indices!=nil,@"cluster buffer");}
        if(optical.effort){
            double begin=us();
            if(optical.counts){
                optical.counters=[dev newBufferWithLength:8*sizeof(uint32_t) options:MTLResourceStorageModeShared];
                check(optical.counters!=nil,@"optical counters");
            }
            for(auto &m:materials){
                bool eligible=m.d.mrc.z<0&&m.d.mrc.x==0&&m.d.optics.x==0&&m.n==white&&m.m==white&&m.e==white;
                int law=eligible?(m.t==white?1:2):0;
                optical.kind.push_back(law);
                if(law&&!optical.program[law])optical.program[law]=pipeline(@"shade",true,false,false,false,false,law);
            }
            optical.current.resize(batches.size());
            for(auto &b:batches)if(optical.kind[b.mat])optical.admitted++;else optical.fallback++;
            optical.build=us()-begin;
        }
        if(charts.effort)charts.build(dev,batches,materials,xyz,static_cast<const uint32_t*>(indices.contents),
            !live&&!placed&&layered&&!rayMaps&&needsDepth()&&(rayDonors||gather==3));
        std::vector<std::vector<int>> placements;
        if(occlude){
            if(placed){
                for(int i=0;i<int(batches.size());i++)placements.push_back({i});
            }else{
                std::map<std::pair<int,bool>,std::vector<int>> groups;
                for(int i=0;i<int(batches.size());i++){
                    groups[{batches[i].obj,batches[i].turn!=0}].push_back(i);
                }
                // Metal requires homogeneous primitive kinds within a bottom level.
                for(auto &entry:groups)placements.push_back(std::move(entry.second));
            }
            hits.init(dev,placements,cache.allValues,white);
        }
        if(gather)for(auto &t:hits.result)t=texture(normalFormat,GRID,GRID,GRID,true);
        if(sourceMethod>=20){
            check(!beams.serialAperture&&!sourceCoherent,@"domain uses the deterministic spiral and receiver hierarchy");
            if(sourceMethod>=40)beams.domain.occupied=sourceMethod;
            beams.domain.cores=sourceMethod==33;
// policy begin
            // Use the existing disjoint welded-patch link format only
            // when the policy can issue shared contact proposals.
            beams.domain.propose=policyTile();
            if(policyTile())propose=compute(@"proposeCells");
            if((policyTile()||policy==3||policy==6)&&emitterCount>=32){
                bool valid=true;
                std::vector<std::pair<unsigned,unsigned>> spans;
                for(auto &v:batches)if(v.rayVisible()&&v.count){
                    valid&=v.first%3==0;
                    spans.push_back({unsigned(v.first),unsigned(v.first+v.count)});
                }
                std::sort(spans.begin(),spans.end());
                for(size_t j=1;j<spans.size();j++)valid&=spans[j].first>=spans[j-1].second;
                beams.domain.cores=valid; // zero link offset disables all proposals
                printf("proposal_links=%d\n",valid);
            }
// policy end
            beams.domain.contours=(sourceMethod>=30&&sourceMethod<=36)||sourceMethod==42||sourceMethod>=44;
            beams.domain.compile(dev,beams.atlas,batches,xyz,ids,sourceMethod!=20,sourceMethod>=23?capacity:0);
            if(sourceMethod>=23){
                check(cameraOwner,@"receiver domains require primary coverage");
                beams.domain.bounds=compute(@"domainBounds");beams.domain.cells=compute(@"domainCells");
            }
        }else if(aperture){
            size_t count=0;
            for(auto &b:batches)count+=b.count/3;
            size_t bytes=4ull*capacity*6*beams.apertureSide*beams.apertureSide*(beams.apertureLimit+1)+48ull*count;
            check(bytes<UINT32_MAX,@"aperture address limit");
            beams.build=compute(@"apertureBuild");
            beams.atlas=[dev newBufferWithLength:bytes options:MTLResourceStorageModePrivate];
            check(beams.atlas!=nil,@"aperture candidate buffer");
        }
        double visibilityBegin=us();
        if(occlude)rays.init(dev,queue,vertices,indices,placements,batches,turnLeaves,mixedOpacity);
        if(binary.mode==3){
            for(auto &b:batches)check(b.d.mrc.z<0,@"opaque binary specialization cannot admit masks");
            printf("binary_mode=3 original_tree=1\n");
        }else if(binary.mode)binary.init(dev,queue,vertices,indices,placements,batches);
        if(turns)printf("turn_leaves=%d visibility_init_us=%.3f\n",turnLeaves,us()-visibilityBegin);
        printf("device=%s os=%s native=%dx%d shadow=%d grid=%d donors=%d vertices=%lu triangles=%d draws=%zu objects=%zu materials=%zu maps=%lu init_us=%.3f\n",dev.name.UTF8String,NSProcessInfo.processInfo.operatingSystemVersionString.UTF8String,W,H,S,dim,weighted.mode?0:capacity*PER_LIGHT,v.length/32,triangles,batches.size(),objects.size(),materials.size(),cache.count,us());
    }
    #include "live_state.h"
    void update(NSDictionary *f,const Edit &ed){
        a.eye=vec(f[@"eye"])+v4(ed.camera);a.forward=vec(f[@"forward"]);a.right=vec(f[@"right"]);a.up=vec(f[@"up"]);
        float3 R=normalize(a.right.xyz),U=normalize(a.up.xyz),F=a.forward.xyz;
        check(length(a.right.xyz)>0&&length(a.up.xyz)>0&&fabs(length(F)-1)<0.001&&fabs(dot(R,U))+fabs(dot(F,U))+fabs(dot(R,F))<0.001,@"invalid basis");
        a.forward=v4(turn(F,R,ed));a.right=v4(turn(a.right.xyz,R,ed));a.up=v4(turn(a.up.xyz,R,ed));
        a.lightCount=lightCount(f);
        for(int i=0;i<a.lightCount;i++){
            NSDictionary *point=f[@"lights"][i];
            check(!point||[point isKindOfClass:NSDictionary.class],@"expected light object");
            a.light[i]=vec(point?point[@"position"]:f[i?@"light2":@"light"])+v4(ed.lamp[i]);
            a.power[i]=vec(point?point[@"power"]:f[i?@"power2":@"power"]);
            if(emitterCount)a.lampOptions[i].w=number(point[@"radius"]?:@0);
            check(simd_reduce_min(a.power[i].xyz)>=0,@"negative radiant intensity");
        }
        a.ambient=vec(f[@"ambient"]);a.tint=vec(f[@"tint"]);a.tint.w=bounce;
        NSArray *offsets=f[@"offsets"];float3 lo=INFINITY+float3{},hi=-INFINITY+float3{};
        for(auto &b:batches){
            check(size_t(b.obj)<offsets.count,@"missing object offset");
            b.d=materials[b.mat].d;b.d.placement=b.placement;b.d.normals=b.normals;b.d.offset=vec(offsets[b.obj]);
            if(b.turn)b.d.mrc.w=float(b.turn);
            if(auto it=ed.changes.find(b.obj);it!=ed.changes.end()){
                b.d.offset+=v4(it->second.mesh);
                b.d.mrc.y=std::clamp(b.d.mrc.y+it->second.finish,0.f,1.f);
            }
            lo=min(lo,b.lo+b.d.offset.xyz);hi=max(hi,b.hi+b.d.offset.xyz);
        }
        if(beams.domain.top)beams.domain.bind(beams.atlas,batches);
        if(family.plain)family.bind(batches,materials,white);
        if(optical.effort)optical.bind(batches,a.tint.xyz);
        a.features=features;if(occlude)hits.update(batches,materials);a.ambient.w=weighted.mode?3:gather;
        a.lo=v4(lo);a.extent=v4(max(hi-lo,float3{.01,.01,.01}));
    }
    bool visible(float3 lo,float3 hi,float3 offset,int face){
        float3 p=(lo+hi)*.5f+offset;
        float3 h=(hi-lo)*.5f;
        if(face<0){
            if(a.projection.z)return true;
            float3 d=p-a.eye.xyz,F=a.forward.xyz,R=a.right.xyz/length_squared(a.right.xyz),U=a.up.xyz/length_squared(a.up.xyz);
            for(auto n:{F+R,F-R,F+U,F-U})if(dot(d,n)+dot(h,abs(n))<0)return false;
            return dot(d,F)+dot(h,abs(F))>=NEAR_Z;
        }
        float3 d=p-a.light[face/6].xyz;
        int k=(face%6)/2,j=(k+1)%3,l=(k+2)%3;
        float far=(face%2?-d[k]:d[k])+h[k];
        return far>=NEAR_Z&&fabs(d[j])-h[j]<=far&&fabs(d[l])-h[l]<=far;
    }
    void raster(id<MTLCommandBuffer> cb,int face,Texture dst,bool identify=false){
        bool eye=face<0, rsm=bounce&&gather!=3&&!rayDonors;
        bool resolve=eye&&cameraOwner&&!identify;
        uint32_t next=1;
        auto pass=[MTLRenderPassDescriptor renderPassDescriptor];
        bool layers=layered&&!eye;
        if(layers)pass.renderTargetArrayLength=6*a.lightCount;
        auto dz=pass.depthAttachment;dz.texture=eye?z:lightZ;dz.slice=eye?0:face;
        dz.loadAction=MTLLoadActionClear;dz.clearDepth=0;dz.storeAction=eye?MTLStoreActionDontCare:MTLStoreActionStore;
        if(identify)dz.storeAction=MTLStoreActionStore;
        if(resolve)dz.loadAction=MTLLoadActionLoad;
        for(int j=0;j<(eye?1:rsm?2:0);j++){
            auto c=pass.colorAttachments[j];c.texture=eye?dst:(j?lightN:lightC);c.slice=eye?0:face;
            c.loadAction=MTLLoadActionClear;c.storeAction=MTLStoreActionStore;
            float3 sky=a.ambient.xyz;
            for(int k=0;k<3;k++){float x=powf(1.65f*std::max(sky[k],0.f),1.24f);sky[k]=powf(x/(.74f+x),1/2.2f);}
            if(live)sky=float3{0,0,0};
            c.clearColor=eye?MTLClearColorMake(sky.x,sky.y,sky.z,1):MTLClearColorMake(0,0,0,0);
            if(identify)c.clearColor=MTLClearColorMake(0,0,0,0);
        }
        auto enc=[cb renderCommandEncoderWithDescriptor:pass];
        if(eye&&weighted.receiver&&weighted.count)[enc setFragmentBuffer:weighted.counts offset:0 atIndex:12];
        if(eye&&beams.side>=0){
            [enc setFragmentBuffer:beams.atlas offset:0 atIndex:14];
            if(beams.audit)[enc setFragmentBuffer:beams.counts offset:0 atIndex:15];
        }
        if(eye&&optical.counts)[enc setFragmentBuffer:optical.counters offset:0 atIndex:11];
        enc.label=identify?@"Camera coverage":eye?@"Native camera":@"Point face";
        [enc setDepthStencilState:resolve?nearest:test];
        if(resolve&&family.width){
            [enc setFragmentBuffer:family.records offset:0 atIndex:18];
            if(family.escape)[enc setFragmentBuffer:family.cones offset:0 atIndex:22];
            if(family.packed)[enc setFragmentBuffer:family.fans offset:0 atIndex:21];
            if(family.audit)[enc setFragmentBuffer:family.counts offset:0 atIndex:20];
        }
// collective begin
        if(resolve&&arcs.jobs){
            [enc setFragmentBuffer:arcs.jobs offset:0 atIndex:25];
            [enc setFragmentBuffer:arcs.args offset:0 atIndex:26];
        }
// collective end
        if(resolve)[enc setFragmentTexture:owners atIndex:12];
        [enc setVertexBuffer:vertices offset:0 atIndex:0];
        [enc setVertexBytes:&a length:sizeof(a) atIndex:1];[enc setVertexBytes:&face length:sizeof(face) atIndex:3];
        if(!eye&&rsm)[enc setFragmentBytes:&a length:sizeof(a) atIndex:1];
        if(eye&&!identify){
            if(occlude){
                [enc setFragmentBuffer:vertices offset:0 atIndex:5];[enc setFragmentBuffer:indices offset:0 atIndex:6];
                [enc setFragmentBuffer:hits.starts offset:0 atIndex:7];[enc setFragmentBuffer:hits.records offset:0 atIndex:8];
                for(Texture t in hits.textures)[enc useResource:t usage:MTLResourceUsageRead stages:MTLRenderStageFragment];
                if(binary.mode){
                    [enc setFragmentAccelerationStructure:(binary.mode==3?rays.top:binary.tree.top) atBufferIndex:16];
                    for(id<MTLAccelerationStructure> tree in binary.tree.groups)[enc useResource:tree usage:MTLResourceUsageRead stages:MTLRenderStageFragment];
                }
                [enc setFragmentAccelerationStructure:rays.top atBufferIndex:4];
                for(id<MTLAccelerationStructure> tree in rays.groups)[enc useResource:tree usage:MTLResourceUsageRead stages:MTLRenderStageFragment];
            }
            [enc setFragmentBytes:&a length:sizeof(a) atIndex:1];[enc setFragmentTexture:lightZ atIndex:3];
            if(optical.atlas)[enc setFragmentTexture:opticalAtlas atIndex:11];
            for(int j=0;j<6;j++)[enc setFragmentTexture:gather?hits.result[j]:fields[j] atIndex:4+j];
        }
        if(live&&eye&&!identify){
            [enc setRenderPipelineState:skyPipeline];
            [enc setDepthStencilState:nil];
            [enc drawPrimitives:MTLPrimitiveTypeTriangle vertexStart:0 vertexCount:3];
            [enc setDepthStencilState:resolve?nearest:test];
        }
        int last=-1;
        if(eye&&live)simpleDraws=0;
        for(unsigned index:order){
            const auto &b=batches[index];
            if(!b.active||(identify&&b.blend))continue;
            const ChartRange *patch=layers&&!rsm&&!charts.ranges.empty()?&charts.ranges[index]:nullptr;
            if(patch&&patch->skip)continue;
            if(patch&&!patch->count)patch=nullptr;
            if(!layers&&!visible(b.lo,b.hi,b.d.offset.xyz,face))continue;
            int law=eye&&optical.effort&&!b.turn?optical.kind[b.mat]:0;
            if(b.turn){
                [enc setRenderPipelineState:eye?turnEye:turnDepth];
                [enc setFragmentBuffer:vertices offset:0 atIndex:5];
                [enc setFragmentBytes:&a length:sizeof(a) atIndex:1];
                [enc setFragmentTexture:materials[b.mat].t atIndex:0];
                last=-1;
            }else if(b.mat!=last){
                int mask=b.d.mrc.z>=0;
                auto &table=b.blend?transparent:camera;
                if(b.blend){
                    [enc setDepthStencilState:transparentDepth];
                    [enc setFrontFacingWinding:MTLWindingCounterClockwise];
                    [enc setCullMode:MTLCullModeBack];
                }
                // A metal override can activate traced return on any frame.
                bool simple=live&&eye&&liveSimple[b.mat]&&b.d.mrc.x==0;
                [enc setRenderPipelineState:identify?coverage[mask]:simple?simpleCamera:law?optical.program[law]:eye?table[mask][needsSecondary(b.d)]:(rsm?reflect[mask]:shadow[mask])];
                const auto &m=materials[b.mat];[enc setFragmentTexture:m.t atIndex:0];
                if(eye||rsm)[enc setFragmentTexture:m.m atIndex:1];
                if(eye)[enc setFragmentTexture:m.e atIndex:2];
                if(eye||rsm)[enc setFragmentTexture:m.n atIndex:10];
                last=b.mat;
            }
            if(live&&eye&&liveSimple[b.mat]&&b.d.mrc.x==0)simpleDraws++;
            size_t drawBytes=hits.placed?sizeof(Draw):sizeof(FlatDraw);
            [enc setVertexBytes:&b.d length:drawBytes atIndex:2];[enc setFragmentBytes:(law?&optical.current[index]:&b.d) length:drawBytes atIndex:2];
            if(layers){
                // Merge adjacent chunks only while their complete face lists
                // match. Empty ranges break a run and never draw.
                int faces[6*MAX_LIGHTS],next[6*MAX_LIGHTS],n=0,first=0,count=0;
                auto flush=[&](){
                    if(!n)return;
                    [enc setVertexBytes:faces length:n*sizeof(int) atIndex:3];
                    [enc drawIndexedPrimitives:MTLPrimitiveTypeTriangle indexCount:count indexType:MTLIndexTypeUInt32
                        indexBuffer:(patch?charts.indices:indices) indexBufferOffset:4ull*first instanceCount:n];
                    draws++;submitted+=n*(count/3);
                };
                auto add=[&](int start,int size,float3 lo,float3 hi){
                    int m=0;
                    for(int f=0;f<6*a.lightCount;f++)if(visible(lo,hi,b.d.offset.xyz,f))next[m++]=f;
                    if(m!=n||!std::equal(next,next+m,faces)||start!=first+count){
                        flush();std::copy(next,next+m,faces);n=m;first=start;count=0;
                    }
                    count+=size;
                };
                auto submit=[&](const auto &range){
                    if(!prune||range.chunks.size()==1)add(range.first,range.count,range.lo,range.hi);
                    else for(const auto &c:range.chunks)add(c.first,c.count,c.lo,c.hi);
                };
                if(patch)submit(*patch);else submit(b);
                flush();continue;
            }
            auto issue=[&](int first,int count){
                if(!count)return;
                if(identify||resolve){
                    check(uint32_t(count/3)<=UINT32_MAX-next,@"camera primitive ID overflow");
                    [enc setFragmentBytes:&next length:sizeof(next) atIndex:13];
                    next+=count/3;
                }
                // Diagnostic only. Keep all ownership IDs and ray geometry,
                // suppress shading draws for non-dielectrics after the prepass.
                if(resolve&&family.isolate&&b.d.optics.x<=0)return;
                if(resolve&&(sourceMethod==40||sourceMethod==42)){
                    // Coverage IDs count submitted draws and may skip culled
                    // geometry. Charts use the immutable packet face index.
                    uint32_t base=1+first/3;
                    [enc setFragmentBytes:&base length:sizeof(base) atIndex:29];
                }
                if(resolve&&family.width){
                    uint32_t base=1+first/3;
                    [enc setFragmentBytes:&base length:sizeof(base) atIndex:19];
                }
                [enc drawIndexedPrimitives:MTLPrimitiveTypeTriangle indexCount:count indexType:MTLIndexTypeUInt32 indexBuffer:indices indexBufferOffset:4ull*first];
                draws++;submitted+=count/3;
            };
            if(live||!prune||b.chunks.size()==1){issue(b.first,b.count);continue;}
            int first=0,count=0;
            for(const auto &c:b.chunks){
                if(visible(c.lo,c.hi,b.d.offset.xyz,face)){
                    if(!count)first=c.first;
                    count+=c.count;
                }else{issue(first,count);count=0;}
            }
            issue(first,count);
        }
        [enc endEncoding];
    }
    // Diagnostic readback only, after frame completion. Copy one active
    // slice at a time so audit staging stays independent of light count.
    void saveDepth(NSString *path){
        check(needsDepth(),@"no point depth map for this route");
        size_t bytes=sizeof(float)*S*S;
        auto data=[dev newBufferWithLength:bytes options:MTLResourceStorageModeShared];
        check(data!=nil,@"depth staging");
        FILE *fp=fopen(path.fileSystemRepresentation,"wx");check(fp,@"depth output");
        for(int f=0;f<6*a.lightCount;f++){
            auto cb=[queue commandBuffer];auto e=[cb blitCommandEncoder];
            [e copyFromTexture:lightZ sourceSlice:f sourceLevel:0 sourceOrigin:MTLOriginMake(0,0,0)
                sourceSize:MTLSizeMake(S,S,1) toBuffer:data destinationOffset:0
                destinationBytesPerRow:S*sizeof(float) destinationBytesPerImage:bytes];
            [e endEncoding];[cb commit];[cb waitUntilCompleted];
            check(cb.status==MTLCommandBufferStatusCompleted,cb.error.description?:@"depth readback");
            check(fwrite(data.contents,1,bytes,fp)==bytes,@"depth write");
        }
        check(!fclose(fp),@"depth close");
    }
    void traceFaces(id<MTLCommandBuffer> cb){
        // One full-face triangle per layer writes hardware depth directly.
        // Greater against a zero clear leaves misses at zero.
        auto pass=[MTLRenderPassDescriptor renderPassDescriptor];
        pass.renderTargetArrayLength=6*a.lightCount;
        auto z=pass.depthAttachment;z.texture=lightZ;z.clearDepth=0;
        z.loadAction=MTLLoadActionClear;z.storeAction=MTLStoreActionStore;
        auto enc=[cb renderCommandEncoderWithDescriptor:pass];
        enc.label=@"Current point depth from geometry rays";
        [enc setRenderPipelineState:mapPipeline];[enc setDepthStencilState:test];
        [enc setFragmentBytes:&a length:sizeof(a) atIndex:1];
        [enc setFragmentAccelerationStructure:rays.top atBufferIndex:4];
        [enc setFragmentBuffer:vertices offset:0 atIndex:5];[enc setFragmentBuffer:indices offset:0 atIndex:6];
        [enc setFragmentBuffer:hits.starts offset:0 atIndex:7];[enc setFragmentBuffer:hits.records offset:0 atIndex:8];
        for(Texture t in hits.textures)[enc useResource:t usage:MTLResourceUsageRead stages:MTLRenderStageFragment];
        for(id<MTLAccelerationStructure> tree in rays.groups)[enc useResource:tree usage:MTLResourceUsageRead stages:MTLRenderStageFragment];
        [enc drawPrimitives:MTLPrimitiveTypeTriangle vertexStart:0 vertexCount:3 instanceCount:6*a.lightCount];
        [enc endEncoding];draws++;submitted+=6*a.lightCount;
    }
    id<MTLCommandBuffer> encode(Texture dst){
        double begin=us();auto cb=[queue commandBuffer];draws=submitted=0;
        changedVertices=refits=0;
        id<MTLComputeCommandEncoder> skinEncoder=nil;
        for(auto &[i,s]:skins){
            if(!batches[i].refit)continue;
            if(!skinEncoder){
                skinEncoder=[cb computeCommandEncoder];
                skinEncoder.label=@"Pose changed surfaces";
                [skinEncoder setComputePipelineState:deform];
            }
            [skinEncoder setBuffer:s.rest offset:0 atIndex:0];
            [skinEncoder setBuffer:s.weights offset:0 atIndex:1];
            [skinEncoder setBuffer:palettes.at(s.object).gpu offset:0 atIndex:2];
            [skinEncoder setBuffer:vertices offset:32ull*s.start atIndex:3];
            [skinEncoder dispatchThreads:MTLSizeMake(s.count,1,1) threadsPerThreadgroup:MTLSizeMake(64,1,1)];
            changedVertices+=s.count;refits++;
        }
        [skinEncoder endEncoding];
        if(occlude)rays.build(cb,batches);
        if(binary.mode&&binary.mode!=3)binary.tree.build(cb,batches);
        beams.encode(cb,a,batches,vertices,indices,rays,hits);
        if(rayMaps)traceFaces(cb);
        else if(needsDepth())for(int f=0;f<(layered?1:6*a.lightCount);f++)raster(cb,f,nil);
        charts.submitted+=submitted;charts.draws+=draws;
        boundary(cb,0,begin);
        if(bounce&&!surfaceBounce){
            auto e=[cb computeCommandEncoder];e.label=@"Fresh diffuse return";
            [e setBytes:&a length:sizeof(a) atIndex:0];[e setBuffer:donors offset:0 atIndex:1];
            if(occlude){
                [e setAccelerationStructure:rays.top atBufferIndex:2];
                for(id<MTLAccelerationStructure> tree in rays.groups)[e useResource:tree usage:MTLResourceUsageRead];
            }
            if(beams.residual){
                [e setBuffer:beams.atlas offset:0 atIndex:14];
                if(beams.audit)[e setBuffer:beams.counts offset:0 atIndex:15];
            }
            if(rayDonors||gather){
                [e setBuffer:vertices offset:0 atIndex:5];[e setBuffer:indices offset:0 atIndex:6];
                [e setBuffer:hits.starts offset:0 atIndex:7];[e setBuffer:hits.records offset:0 atIndex:8];
                for(Texture t in hits.textures)[e useResource:t usage:MTLResourceUsageRead];
            }
            if(weighted.mode){
                [e setComputePipelineState:weighted.evaluate];
                [e setBuffer:weighted.table offset:0 atIndex:3];
                if(weighted.count)[e setBuffer:weighted.counts offset:0 atIndex:4];
                for(int j=0;j<6;j++)[e setTexture:fields[j] atIndex:j];
                int n=weighted.res;
                if(weighted.waves){
                    [e setBuffer:weighted.samples offset:0 atIndex:9];
                    [e setComputePipelineState:weighted.trace];
                    [e dispatchThreads:MTLSizeMake(n*n*n,6*weighted.side*weighted.side,1) threadsPerThreadgroup:MTLSizeMake(32,1,1)];
                    [e memoryBarrierWithScope:MTLBarrierScopeBuffers];
                    [e setComputePipelineState:weighted.evaluate];
                }
                [e dispatchThreadgroups:MTLSizeMake(n,n,n) threadsPerThreadgroup:MTLSizeMake(32,1,1)];
            }else if(gather!=3){
                [e setComputePipelineState:collect];
                if(!rayDonors){
                    [e setTexture:lightZ atIndex:0];[e setTexture:lightC atIndex:1];[e setTexture:lightN atIndex:2];
                }
                [e dispatchThreads:MTLSizeMake(a.lightCount*PER_LIGHT,1,1) threadsPerThreadgroup:MTLSizeMake(32,1,1)];
                [e memoryBarrierWithScope:MTLBarrierScopeBuffers];
                if(packDark){
                    [e setComputePipelineState:compact];
                    [e dispatchThreadgroups:MTLSizeMake(1,1,1) threadsPerThreadgroup:MTLSizeMake(compact.threadExecutionWidth,1,1)];
                    [e memoryBarrierWithScope:MTLBarrierScopeBuffers];
                }
                [e setComputePipelineState:transfer];
                if(optical.atlas)[e setTexture:opticalAtlas atIndex:6];
            }
            for(int j=0;j<6;j++)[e setTexture:fields[j] atIndex:j];
            if(!weighted.mode&&gather!=3)[e dispatchThreads:MTLSizeMake(GRID,GRID,GRID) threadsPerThreadgroup:MTLSizeMake(4,4,4)];
            if(gather){
                [e memoryBarrierWithScope:MTLBarrierScopeTextures];
                [e setComputePipelineState:hits.gather];
                for(int j=0;j<6;j++)[e setTexture:hits.result[j] atIndex:6+j];
                [e setTexture:lightZ atIndex:12];
                [e dispatchThreads:MTLSizeMake(GRID,GRID,GRID) threadsPerThreadgroup:MTLSizeMake(4,4,4)];
            }
            if(relay){
                [e memoryBarrierWithScope:MTLBarrierScopeBuffers|MTLBarrierScopeTextures];
                [e setComputePipelineState:again];
                [e dispatchThreads:MTLSizeMake(a.lightCount*PER_LIGHT,1,1) threadsPerThreadgroup:MTLSizeMake(32,1,1)];
                [e memoryBarrierWithScope:MTLBarrierScopeBuffers|MTLBarrierScopeTextures];
                [e setComputePipelineState:transfer];
                [e dispatchThreads:MTLSizeMake(GRID,GRID,GRID) threadsPerThreadgroup:MTLSizeMake(4,4,4)];
            }
            [e endEncoding];
        }
        boundary(cb,1,begin);
        if(cameraOwner){
            raster(cb,-1,owners,true);
// collective begin
            if(arcs.jobs){
                // Host writes only after the preceding frame has completed.
                *static_cast<uint32_t*>(arcs.args.contents)=0;
                arcBoundary(cb,0);
            }
// collective end
            beams.domain.buildCells(cb,a,z,beams.atlas);
// policy begin
            if(propose&&a.lightCount){
                auto e=[cb computeCommandEncoder];
                [e setComputePipelineState:propose];[e setBytes:&a length:sizeof(a) atIndex:0];
                [e setBuffer:beams.atlas offset:0 atIndex:1];[e setAccelerationStructure:rays.top atBufferIndex:2];
                for(id<MTLAccelerationStructure> tree in rays.groups)[e useResource:tree usage:MTLResourceUsageRead];
                [e setBuffer:hits.starts offset:0 atIndex:3];[e setBuffer:hits.records offset:0 atIndex:4];
                [e dispatchThreads:MTLSizeMake(beams.domain.slots(),a.lightCount,1) threadsPerThreadgroup:MTLSizeMake(64,1,1)];
                [e endEncoding];
            }
// policy end
            boundary(cb,2,begin);
            if(stages)printf("coverage_gpu_ms=%.6f\n",stageGPU[2]);
        }
// collective begin
        if(arcs.jobs){
            arcs.gpu[1]=stageGPU[2];
            raster(cb,-1,dst);
            finishArcs(cb,dst);
            return cb;
        }
// collective end
        raster(cb,-1,dst);return cb;
    }
};
#include "live_server.h"
#ifndef ASPECT_EMBEDDED
static void save(Texture t,NSString *path){
    NSMutableData *bytes=[NSMutableData dataWithLength:W*H*4];
    [t getBytes:bytes.mutableBytes bytesPerRow:W*4 fromRegion:MTLRegionMake2D(0,0,W,H) mipmapLevel:0];
    auto provider=CGDataProviderCreateWithCFData((__bridge CFDataRef)bytes);
    auto cs=CGColorSpaceCreateWithName(kCGColorSpaceSRGB);
    auto img=CGImageCreate(W,H,8,32,W*4,cs,kCGBitmapByteOrder32Little|(CGBitmapInfo)kCGImageAlphaNoneSkipFirst,provider,nullptr,false,kCGRenderingIntentDefault);
    auto dest=CGImageDestinationCreateWithURL((__bridge CFURLRef)[NSURL fileURLWithPath:path],CFSTR("public.png"),1,nullptr);
    check(img&&dest,path);CGImageDestinationAddImage(dest,img,nullptr);check(CGImageDestinationFinalize(dest),path);
    CFRelease(dest);CGImageRelease(img);CGColorSpaceRelease(cs);CGDataProviderRelease(provider);
}
static int parse(NSString *v){
    NSScanner *scan=[NSScanner scannerWithString:v];int n;
    check([scan scanInt:&n]&&scan.isAtEnd&&n>=0,@"expected nonnegative integer");
    return n;
}
static CAMetalLayer *window(Engine &engine,NSWindow **out);
static void events(Engine &engine,Edit &ed,NSWindow *win);
int main(int argc,char **argv){@autoreleasepool{
    setbuf(stdout,nullptr);
    NSString *scene=nil,*frames=nil,*out=nil;
    NSMutableIndexSet *selected=[NSMutableIndexSet indexSet];
    WeightedPlan weights;
    bool sourceCoherent=false;int sourceMethod=0,sourceSeed=0;int emitterCount=0;bool emitterShared=false,emitterOpaque=false,aperture=false,classifyOnly=false;
    int surfaceBounce=0,returnPatch=0,returnControl=0,returnSeed=0;bool donorSky=false;
    GlassFamily family;
    int glassInterfaces=0;
    bool serialAperture=false;
    int binaryMode=0;
    bool dynamicMask=false,allOpaque=false;
    bool hard=false,mapped=false,legacy=false,noOwner=false,mixed=false,contract=false,hardware=false,ceiling=false;
    int beamSide=-1;bool beamAudit=false,beamScalar=false,beamResidual=false,beamBatch=false,beamSingle=false,beamWitness=false;int optics=0;float opticalError=0;bool countOptics=false,atlasOptics=false;
    int effort=0;bool mergeOnly=false;double tolerance=0;
    bool cameraOwner=false;
// collective begin
// policy begin
    int policy=0;
// policy end
    int arcMode=0,arcRings=64,arcLimit=65536,arcClear=0;
// collective end
    bool saveDepth=false,specializeCamera=false,autoRoute=false,fullCamera=false,queryLandings=false,orderedLandings=false,localLandings=false,windowLandings=false;
    bool capture=false,interactive=false,bounce=true,prune=true,play=false,visible=false,rayDirect=false,cluster=false,stages=false,exercise=false,relay=false;int gather=0;
    bool reflect=false,noReflect=false,normals=false,glass=false,noGlass=false;
    bool skipDark=false,packDark=false;
    int port=-1,start=0,count=-1,shadowSize=512,roughSamples=0;bool traceReturn=false,layered=false,rayDonors=false,planeShadow=false,rayMaps=false,queryMaps=false,alphaDirect=false;
    for(int i=1;i<argc;i++){
        NSString *k=@(argv[i]);
        if([k isEqual:@"--capture"])capture=true;
        else if([k isEqual:@"--window"])interactive=true;
        else if([k isEqual:@"--reflect"])reflect=true;
        else if([k isEqual:@"--no-reflect"])noReflect=true;
        else if([k isEqual:@"--normals"])normals=true;
        else if([k isEqual:@"--no-glass"])noGlass=true;
        else if([k isEqual:@"--glass"])glass=true;
        else if([k isEqual:@"--near"]||[k isEqual:@"--gather"]||[k isEqual:@"--probes"]){
            check(!gather,@"choose one gather mode");
            gather=[k isEqual:@"--near"]?2:[k isEqual:@"--gather"]?1:3;
        }
        else if([k isEqual:@"--relay"])relay=visible=rayDirect=true;
        else if([k isEqual:@"--skip-dark"])skipDark=true;
        else if([k isEqual:@"--glass-plain"])family.plain=true;
        else if([k isEqual:@"--glass-only"])family.isolate=true;
        else if([k isEqual:@"--glass-count"])family.audit=true;
        else if([k isEqual:@"--glass-escape"])family.escape=family.plain=true;
        else if([k isEqual:@"--glass-packed"])family.packed=true;
        else if([k isEqual:@"--glass-invalidate"])family.disabled=true;
        else if([k isEqual:@"--camera-owner"])cameraOwner=true;
        else if([k isEqual:@"--no-camera-owner"])noOwner=true;
        else if([k isEqual:@"--hard-rays"]||[k isEqual:@"--default"])hard=true;
        else if([k isEqual:@"--dynamic-mask"])dynamicMask=true;
        else if([k isEqual:@"--shadow-group"]||[k isEqual:@"--shadow-charts"]||[k isEqual:@"--shadow-opaque"]){
            check(!binaryMode,@"choose one binary geometry policy");
            binaryMode=[k isEqual:@"--shadow-group"]?1:[k isEqual:@"--shadow-charts"]?2:3;
        }
        else if([k isEqual:@"--mapped-o1"])mapped=true;
        else if([k isEqual:@"--legacy-packet"])legacy=true;
        else if([k isEqual:@"--mixed-opacity"])mixed=true;
        else if([k isEqual:@"--contract-landings"])contract=true;
        else if([k isEqual:@"--hardware-landings"])hardware=mixed=true;
        else if([k isEqual:@"--pack-dark"])packDark=true;
        else if([k isEqual:@"--auto"])autoRoute=true;
        else if([k isEqual:@"--full-camera"])fullCamera=true;
        else if([k isEqual:@"--specialize-camera"])specializeCamera=true;
        else if([k isEqual:@"--weighted-receiver"])weights.receiver=true;
        else if([k isEqual:@"--weighted-links"])weights.links=true;
        else if([k isEqual:@"--weighted-any"])weights.any=true;
        else if([k isEqual:@"--weighted-waves"])weights.waves=true;
        else if([k isEqual:@"--weighted-counts"])weights.count=true;
        else if([k isEqual:@"--emitter-coherent"])sourceCoherent=true;
        else if([k isEqual:@"--emitter-serial"])serialAperture=true;
        else if([k isEqual:@"--emitter-classify"])classifyOnly=true;
        else if([k isEqual:@"--emitter-aperture"])aperture=true;
        else if([k isEqual:@"--emitter-opaque"])emitterOpaque=true;
        else if([k isEqual:@"--emitter-shared"])emitterShared=true;
        else if([k isEqual:@"--beam-scalar"])beamScalar=true;
        else if([k isEqual:@"--beam-single"])beamSingle=true;
        else if([k isEqual:@"--beam-batch"])beamBatch=true;
        else if([k isEqual:@"--beam-residual"])beamResidual=true;
        else if([k isEqual:@"--beam-witness"])beamWitness=true;
        else if([k isEqual:@"--beam-audit"])beamAudit=true;
        else if([k isEqual:@"--optical-atlas"])atlasOptics=true;
        else if([k isEqual:@"--optical-counts"])countOptics=true;
        else if([k isEqual:@"--math-merge-only"])mergeOnly=true;
        else if([k isEqual:@"--cluster"])cluster=true;
        else if([k isEqual:@"--stages"])stages=true;
        else if([k isEqual:@"--exercise"])exercise=interactive=capture=true;
        else if([k isEqual:@"--visible"])visible=true;
        else if([k isEqual:@"--ray-direct"])rayDirect=true;
        else if([k isEqual:@"--save-depth"])saveDepth=true;
        else if([k isEqual:@"--query-landings"])queryLandings=true;
        else if([k isEqual:@"--ordered-landings"])orderedLandings=queryLandings=true;
        else if([k isEqual:@"--ceiling-landings"])ceiling=windowLandings=queryLandings=true;
        else if([k isEqual:@"--window-landings"])windowLandings=queryLandings=true;
        else if([k isEqual:@"--local-landings"])localLandings=windowLandings=queryLandings=true;
        else if([k isEqual:@"--query-maps"])queryMaps=rayMaps=true;
        else if([k isEqual:@"--ray-maps"])rayMaps=true;
        else if([k isEqual:@"--alpha-rays"])alphaDirect=true;
        else if([k isEqual:@"--plane-shadow"])planeShadow=true;
        else if([k isEqual:@"--ray-donors"])rayDonors=true;
        else if([k isEqual:@"--donor-sky"])donorSky=true;
        else if([k isEqual:@"--layered"])layered=true;
        else if([k isEqual:@"--occluded"])traceReturn=true;
        else if([k isEqual:@"--whole-draw"])prune=false;
        else if([k isEqual:@"--play"])play=true;
        else if([k isEqual:@"--bypass"])bounce=false;
        else {
            check(i+1<argc,k);NSString *v=@(argv[++i]);
            if([k isEqual:@"--weighted"]){
                weights.mode=[v isEqual:@"cell"]?1:[v isEqual:@"jump"]?2:[v isEqual:@"flat"]?3:[v isEqual:@"sparse"]?4:0;
                check(weights.mode,@"--weighted takes cell, jump, sparse or flat");
            }else if([k isEqual:@"--weighted-side"])weights.side=parse(v);
            else if([k isEqual:@"--weighted-grid"])weights.res=parse(v);
            else if([k isEqual:@"--beam-side"]){beamSide=parse(v);check(beamSide==0||beamSide==16||beamSide==32||beamSide==64||beamSide==128,@"beam side 0 (all rays), 16, 32, 64 or 128");}
            else if([k isEqual:@"--optical-effort"]){
                optics=parse(v);check(optics>=0&&optics<=2,@"--optical-effort takes 0, 1 or 2");
            }else if([k isEqual:@"--optical-error"]){
                const char *p=v.UTF8String;char *tail=nullptr;
                double e=strtod(p,&tail);
                check(tail!=p&&!*tail&&std::isfinite(e)&&e>=0&&e<=255,@"expected display codes in [0,255]");
                opticalError=float(e);if(opticalError>e)opticalError=std::nextafter(opticalError,0.f);
// collective begin
            }else if([k isEqual:@"--clear-integral"]){
                arcClear=parse(v);check(arcClear>=1&&arcClear<=2,@"clear integral 1 coefficient bound or 2 quadrature");
            }else if([k isEqual:@"--collective"]){
                arcMode=parse(v);check(arcMode>=1&&arcMode<=4,@"collective 1 serial, 2 split SIMD, 3 fused SIMD, 4 inline");
            }else if([k isEqual:@"--collective-rings"]){
                arcRings=parse(v);check(arcRings>=1&&arcRings<=4096,@"collective rings 1 to 4096");
            }else if([k isEqual:@"--collective-limit"]){
                arcLimit=parse(v);check(arcLimit>=1&&arcLimit<=524288,@"collective limit 1 to 524288");
// collective end
// policy begin
            }else if([k isEqual:@"--optical-policy"]){
                policy=parse(v);check(policy>=1&&policy<=7,@"optical policy 1 economic, 2 tighter coefficient, 3 visibility, 4 response, 5 prefix, 6 two proposals, 7 tile visibility");
// policy end
            }else if([k isEqual:@"--emitter-method"]){
                sourceMethod=parse(v);
                check((sourceMethod>=1&&sourceMethod<=3)||(sourceMethod>=10&&sourceMethod<=16)||(sourceMethod>=20&&sourceMethod<=24)||(sourceMethod>=30&&sourceMethod<=36)||(sourceMethod>=40&&sourceMethod<=46),@"unknown emitter method");
            }else if([k isEqual:@"--emitter-seed"]){
                sourceSeed=parse(v);check(sourceSeed>0,@"positive emitter seed required");
            }else if([k isEqual:@"--emitter-samples"]){
                emitterCount=parse(v);
                check(emitterCount>=1&&emitterCount<=256,@"--emitter-samples takes 1..256 sphere directions");
            }else if([k isEqual:@"--glass-family"]){
                family.width=parse(v);family.plain=true;
                check(family.width>=1&&family.width<=4,@"--glass-family takes 1..4 exit charts");
            }else if([k isEqual:@"--glass-interfaces"]){
                glassInterfaces=parse(v);
                check(glassInterfaces>=1&&glassInterfaces<=16,@"--glass-interfaces takes 1..16 boundary events");
            }else if([k isEqual:@"--return-control"]){
                returnControl=parse(v);
                check(returnControl>=1&&returnControl<=9,@"--return-control takes 1 (random disk), 2 (target only), 3 (signed), 4 (sky only), 5 (warped sky), 6 (selective), 7 (oriented), 8 (shared edges), 9 (continue seams)");
            }else if([k isEqual:@"--return-seed"]){
                returnSeed=parse(v);check(returnSeed>=0,@"nonnegative return seed required");
            }else if([k isEqual:@"--return-patch"]){
                returnPatch=parse(v);
                check(returnPatch>=1&&returnPatch<=4,@"--return-patch takes 1 (broadcast), 2 (analytic mass), 3 (first variation) or 4 (contact guard)");
            }else if([k isEqual:@"--surface-bounce"]){
                surfaceBounce=parse(v);
                check(surfaceBounce>=1&&surfaceBounce<=256,@"--surface-bounce takes 1..256 cosine directions");
            }else if([k isEqual:@"--math-effort"]){
                effort=parse(v);check(effort>=0&&effort<=2,@"--math-effort takes 0, 1 or 2");
            }else if([k isEqual:@"--math-error"]){
                const char *p=v.UTF8String;char *tail=nullptr;
                tolerance=strtod(p,&tail);
                check(tail!=p&&!*tail&&std::isfinite(tolerance)&&tolerance>=0,@"expected finite nonnegative world distance");
            }else if([k isEqual:@"--serve"])port=parse(v);
            else if([k isEqual:@"--scene"])scene=v;
            else if([k isEqual:@"--frames"])frames=v;
            else if([k isEqual:@"--out"])out=v;
            else if([k isEqual:@"--save-frame"]){capture=true;[selected addIndex:parse(v)];}
            else if([k isEqual:@"--start"])start=parse(v);
            else if([k isEqual:@"--count"])count=parse(v);
            else if([k isEqual:@"--shadow-size"])shadowSize=parse(v);
            else if([k isEqual:@"--rough"]){
                roughSamples=parse(v);
                check(roughSamples==1||roughSamples==4||roughSamples==16,@"--rough takes 1, 4 or 16 samples");
            }
            else check(false,k);
        }
    }
    check(!saveDepth||!interactive,@"depth audit is offline only");
    check(!(skipDark&&packDark)&&(!(skipDark||packDark)||(port<0&&bounce&&!weights.mode&&!gather&&!relay&&!traceReturn)),
          @"choose at most one dark donor policy, with ordinary packet return");
    check(scene&&out,@"world --scene scene.json --out NEW [--frames frames.json] [--start N] [--count N] [--bypass] [--no-reflect] [--no-glass] [--capture | --window]");
    check(int(hard)+int(mapped)+int(legacy)<=1,@"choose one World profile");
    check(port<0||!binaryMode,@"binary geometry requires packet rays");
    check(port<0||(!hard&&!mapped&&!mixed&&!contract&&beamSide<0),@"live transport has a separate ray contract");
    if(port<0&&!legacy&&!mapped)hard=true;
    check(!dynamicMask||(hard&&!binaryMode),@"--dynamic-mask requires hard rays with the original geometry");
    check(!noGlass||(hard&&!glass),@"--no-glass requires packet hard rays and conflicts with --glass");
    bool preferCeiling=false;
    if(hard||mapped){
        check(!rayMaps&&!planeShadow&&!rayDirect&&!alphaDirect&&!gather&&!relay&&!traceReturn&&!visible&&!weights.mode&&!effort&&optics<=1,
              @"profile conflicts with diagnostic settings; use --legacy-packet only for explicit historical experiments");
        reflect=normals=autoRoute=true;
        glass=!noGlass;
        optics=1;
        NSDictionary *packet=json(scene);
        id placed=packet[@"instances"];
        check(!placed||CFGetTypeID((__bridge CFTypeRef)placed)==CFBooleanGetTypeID(),@"instances must be a boolean");
        bool turns=[packet[@"turns"] count]>0;
        bool curved=turns||packet[@"ellipses"]!=nil;
        if(hard){
            if(beamSide<0)beamSide=0;
            layered=rayDonors=queryLandings=true;
            // Only use the measured carrier ceiling on ordinary triangle
            // packets. Preserve requested reducers and independent controls.
            preferCeiling=!curved&&![placed boolValue]&&!orderedLandings&&!windowLandings&&
                !mixed&&!beamSide&&!binaryMode&&!surfaceBounce&&!roughSamples;
            allOpaque=true;
            for(NSDictionary *m in packet[@"materials"])allOpaque&=number(m[@"cutoff"])<0;
            if(!turns&&!windowLandings&&!hardware)orderedLandings=true;
            // The extra pass pays most reliably with cutout overdraw. Never
            // change optical semantics as a result of this scheduling choice.
            if(!curved&&![placed boolValue]&&!noOwner)
                for(NSDictionary *m in packet[@"materials"])cameraOwner|=number(m[@"cutoff"])>=0;
        }else{
            check(beamSide<0&&!mixed&&!contract,@"mapped control cannot enable hard traversal");
            if(curved)queryLandings=layered=true;
        }
    }
    check(!glassInterfaces||(hard&&glass&&port<0),@"--glass-interfaces requires hard packet rendering");
    check(!cameraOwner||!noOwner,@"conflicting camera schedules");
    check(!mixed||(beamSide>=0&&!beamSingle&&!beamWitness),@"mixed opacity needs hardware ray visibility without opaque-only nomination");
    check(!hardware||(hard&&!orderedLandings&&!windowLandings&&!contract),@"native nearest has its own tie policy");
    check(!mixed||!windowLandings,@"window requires opaque carrier proposals");
    check(!contract||(mixed&&orderedLandings&&!windowLandings),@"contracted contacts require ordered mixed opacity");
    check(beamSide<0||(!rayDirect&&!rayMaps&&!gather&&!planeShadow&&!alphaDirect&&!relay&&!traceReturn&&!visible),
          @"hard rays cannot mix direct visibility models");
    printf("transport=%s camera_owner=%d mixed_opacity=%d contracted=%d\n",
           port>=0?"live-rays":beamSide>=0?"hard-rays":mapped?"mapped-o1":"legacy-packet",cameraOwner,mixed,contract);
    check(!atlasOptics||optics==2,@"--optical-atlas requires --optical-effort 2");
    check((!optics||port<0)&&(!countOptics||optics)&&(!opticalError||optics==2),@"optical options require packet compilation, positive error requires effort 2");
    check(!effort||port<0,@"scene compiler currently supports packet rendering only");
    check(!weights.receiver||(weights.mode&&!weights.links),@"receiver visibility requires --weighted without --weighted-links");
    check(weights.mode||(!weights.count&&!weights.links),@"weighted options require --weighted");
    check(!(weights.any||weights.waves)||(weights.mode&&orderedLandings&&!windowLandings),
          @"weighted any-hit and wave tests require --weighted and --ordered-landings");
    if(weights.mode){
        check(port<0&&bounce&&!rayDirect&&!gather&&!relay&&!traceReturn&&optics<=1,
              @"weighted transfer requires packet indirect, point maps, no other gather and O0 or O1");
        check((weights.side==4||weights.side==8)&&weights.res>=2&&weights.res<=32,
              @"weighted side 4 or 8, grid 2..32");
        queryLandings=rayDonors=true;
    }
    check(!returnSeed||returnControl,@"--return-seed requires --return-control");
    check(!donorSky||surfaceBounce,@"donor sky requires --surface-bounce");
    check(!surfaceBounce||port<0,@"surface bounce requires hard packet rendering");
    if(port>=0){
        check(!returnPatch&&!returnControl&&!family.plain&&!family.isolate&&!family.packed&&!family.audit&&!family.disabled&&!family.escape,
              @"return patch and glass tests require packet rendering");
        check(!sourceMethod&&!sourceSeed&&!sourceCoherent&&!emitterCount&&!emitterShared&&!emitterOpaque&&!aperture&&!classifyOnly&&!serialAperture,@"sphere sources require packet rendering");
        check(!queryLandings,@"query landings are packet-only");
        check(port<=65535&&!interactive&&!frames&&!capture&&!saveDepth&&!stages&&!cluster&&!gather&&!relay&&!traceReturn&&!rayMaps&&!layered&&!planeShadow,@"unsupported live configuration");
        return serve(port,scene,out,bounce,reflect&&!noReflect,normals,glass,roughSamples);
    }
    frames=frames?:join(scene.stringByDeletingLastPathComponent,@"frames.json");
    NSArray *poses=json(frames);check([poses isKindOfClass:NSArray.class]&&size_t(start)<poses.count,@"frame range");
    if(exercise){count=9;play=false;}
    if(count<0)count=interactive?INT_MAX:int(poses.count-start);
    check(!weights.receiver||!weights.count||count==1,@"receiver counts are single-frame diagnostics");
    check(!weights.count||(!interactive&&uint64_t(count)*weights.res*weights.res*weights.res*6*weights.side*weights.side*(weights.any?MAX_LIGHTS:1)<=UINT32_MAX),@"weighted diagnostic counters need a shorter offline range");
    check(count>0&&(interactive||size_t(start)+count<=poses.count),@"count outside available poses");
    check(!selected.count||(!interactive&&selected.firstIndex>=NSUInteger(start)&&selected.lastIndex<NSUInteger(start+count)),@"--save-frame requires in-range offline poses");
    auto fm=NSFileManager.defaultManager;
    check(![fm fileExistsAtPath:out]&&[fm createDirectoryAtPath:out withIntermediateDirectories:YES attributes:nil error:nil],@"need new output directory");
    FILE *csv=fopen(join(out,@"frames.csv").fileSystemRepresentation,"wx");check(csv,@"CSV open");
    fprintf(csv,"frame,begin_us,updated_us,submitted_us,done_us,gpu_ms,draws,triangles,allocated_bytes,present_s,map_gpu_ms,return_gpu_ms,map_wall_ms,return_wall_ms\n");
    check(!fullCamera||!specializeCamera,@"choose one camera override");
    if(autoRoute){
        specializeCamera=!fullCamera;
        // Select once, before compilation. Both costs scale with light count.
        // Compare submitted scene size per light to the six-face sample count.
        // Stay stable through edits. Explicit map switches still take priority.
        if(!rayMaps&&!layered){
            uint64_t triangles=0;
            NSDictionary *packet=json(scene);
            triangles+=2*[packet[@"ellipses"] count];
            for(NSDictionary *d in packet[@"draws"])triangles+=integer(d[@"count"])/3;
            uint64_t samples=6ull*shadowSize*shadowSize;
            bool useDepth=!rayDirect||planeShadow||gather;
            queryMaps=rayMaps=useDepth&&triangles>4*samples;
            layered=!rayMaps;
            printf("auto_triangles=%llu face_samples=%llu\n",triangles,samples);
        }
        rayDonors=gather!=3&&(bounce||rayMaps||beamSide>=0);
    }
    printf("auto_route=%d\n",autoRoute);
    check(!(windowLandings&&orderedLandings),@"choose either exhaustive or windowed ordering");
    check(!serialAperture||aperture,@"serial aperture comparison needs --emitter-aperture");
    Engine engine;engine.beams.serialAperture=serialAperture;engine.weighted=weights;engine.queryLandings=queryLandings;engine.orderedLandings=orderedLandings||windowLandings;
// collective begin
    check(arcMode||(arcRings==64&&arcLimit==65536),@"collective modifiers need --collective");
    check(!(arcMode||arcClear)||port<0,@"collective is for packets");
    engine.arcs.clear=arcClear;engine.arcs.mode=arcMode;engine.arcs.rings=arcRings;engine.arcs.limit=arcLimit;
// collective end
// policy begin
    check(!policy||(!arcMode&&!arcClear&&sourceMethod==36&&port<0),@"optical policy needs packet method 36 without a separate collective override");
    engine.policy=policy;
// policy end
    bool finiteLamp=false;
    for(NSDictionary *pose in poses)for(NSDictionary *light in pose[@"lights"]){
        float radius=number(light[@"radius"]?:@0);
        check(radius>=0,@"negative emitter radius");
        finiteLamp|=radius>0;
    }
    if(finiteLamp){
        check(beamSide==0,@"positive light radius requires hard rays");
        check(sourceMethod||(!sourceSeed&&!sourceCoherent),@"emitter modifiers need a method");
        engine.sourceCoherent=sourceCoherent;
        engine.sourceMethod=sourceMethod;engine.sourceSeed=sourceSeed?:1;
        engine.emitterCount=emitterCount?:8;
        engine.emitterShared=emitterShared;engine.emitterOpaque=emitterOpaque;engine.aperture=aperture;engine.classifyOnly=classifyOnly;
        // Do not inject centre-only donors when an emitter is extended.
        if(!surfaceBounce)surfaceBounce=4;
    }else check(!sourceMethod&&!sourceSeed&&!sourceCoherent&&!emitterCount&&!emitterShared&&!emitterOpaque&&!aperture&&!classifyOnly,@"sphere controls require a positive packet light radius");
    if(preferCeiling&&!finiteLamp){
        ceiling=windowLandings=true;
        orderedLandings=false; // engine keeps the ordered reducer inside the clipped interval
        // Specialize visibility only when immutable packet coverage makes the
        // fallback dead. Explicit traversal experiments retain their old path.
        if(allOpaque&&!dynamicMask&&!glassInterfaces)binaryMode=3;
    }
    engine.binary.mode=binaryMode;
    check(!returnControl||(hard&&port<0&&surfaceBounce&&!returnPatch&&allOpaque&&!finiteLamp&&!glassInterfaces),
          @"conditional return needs opaque hard packet, point lamps, surface bounce, ordinary glass and no patch");
    engine.returnControl=returnControl;engine.returnSeed=returnSeed;
    check(!returnPatch||(hard&&surfaceBounce>=4&&surfaceBounce%4==0&&allOpaque&&!finiteLamp&&!glassInterfaces),
          @"patch return needs opaque coverage, point hard rays, ordinary glass and a positive multiple of four bounce samples");
    engine.returnPatch=returnPatch;
    engine.surfaceBounce=surfaceBounce;engine.donorSky=donorSky;
    if(family.escape&&!family.width){family.only=true;family.width=1;}
    check(!family.plain||(!surfaceBounce&&!weights.mode&&optics==1&&!effort),@"glass chart tests use ordinary flat shading");
    check(!(family.audit||family.packed||family.disabled)||family.width,@"glass diagnostics need --glass-family");
    check(!family.isolate||(cameraOwner&&!interactive),@"--glass-only needs offscreen --camera-owner");
    check(!(family.plain||family.isolate)||glassInterfaces,@"glass tests need --glass-interfaces");
    if(family.plain||family.isolate)
        printf("glass_plain=%d glass_family=%d glass_packed=%d glass_invalidate=%d glass_only=%d glass_count=%d glass_escape=%d\n",
               family.plain,family.only?0:family.width,family.packed,family.disabled,family.isolate,family.audit,family.escape);
    engine.family=family;
    engine.glassInterfaces=glassInterfaces;
    engine.skipDark=skipDark;engine.packDark=packDark;
    engine.cameraOwner=cameraOwner;
    engine.mixedOpacity=mixed;engine.contractLandings=contract;engine.hardwareLandings=hardware;engine.ceilingLandings=ceiling;
    check(!ceiling||!localLandings,@"choose one contact interval");
    engine.windowLandings=windowLandings;
    engine.localLandings=localLandings;
    if(localLandings)printf("local_landings=1\n");
    if(ceiling)puts("ceiling_landings=1 empirical carrier depth bound. Use --ordered-landings for exhaustive candidate replay.");
    else if(windowLandings)printf("window_landings=1\n");
    if(orderedLandings)printf("ordered_landings=1\n");
    if(queryLandings)printf("query_landings=1\n");
    engine.beams.scalar=beamScalar;engine.beams.side=beamSide;engine.beams.audit=beamAudit;check(!beamAudit||beamSide>=0,@"beam audit requires --beam-side");
    engine.beams.single=beamSingle;check(!beamSingle||beamSide>=0,@"single requires beam visibility");
    engine.beams.batch=beamBatch;check(!beamBatch||(beamSide>=0&&!beamAudit&&!interactive),@"batch requires offscreen beams without audit");
    engine.beams.residual=beamResidual;
    check(!beamResidual||(beamSide>0&&engine.orderedLandings&&(!engine.windowLandings||ceiling)),@"beam residual requires positive side and exhaustive or ceiling ordering");
    engine.beams.witness=beamWitness;check(!beamWitness||(beamSide>0&&!beamScalar),@"beam witnesses need positive --beam-side without --beam-scalar");
    engine.optical.atlas=atlasOptics;engine.optical.effort=optics;engine.optical.tolerance=opticalError;engine.optical.counts=countOptics;engine.specializeCamera=specializeCamera;
    check(!mergeOnly||effort==2,@"--math-merge-only requires --math-effort 2");
    engine.charts.mergeOnly=mergeOnly;
    engine.charts.effort=effort;engine.charts.tolerance=tolerance;
    printf("specialize_camera=%d\n",specializeCamera);
    engine.mayToggleBounce=interactive;engine.bounce=bounce;engine.prune=prune;check(!relay,@"use frozen player for relay");
    check(!gather||bounce,@"gather requires indirect lighting");
    reflect=(reflect||gather)&&!noReflect;
    check(!roughSamples||reflect,@"--rough requires reflection");
    engine.features={float(reflect),float(normals),float(glass),0};
    check(!rayMaps||!layered,@"choose --ray-maps or --layered");
    check(!rayMaps||!rayDirect||planeShadow||gather,@"full direct rays without gathering consume no ray map");
    check(!alphaDirect||rayDirect,@"--alpha-rays requires --ray-direct");
    if(rayMaps){
        rayDonors=gather!=3;
        alphaDirect=rayDirect;
    }
    engine.queryMaps=queryMaps;printf("query_maps=%d\n",queryMaps);
    engine.rayMaps=rayMaps;engine.alphaDirect=alphaDirect;
    printf("ray_maps=%d alpha_direct=%d\n",rayMaps,alphaDirect);
    check(!rayDonors||((bounce||rayMaps||beamSide>=0)&&gather!=3),@"--ray-donors requires indirect without --probes");
    engine.planeShadow=planeShadow;printf("plane_shadow=%d\n",planeShadow);
    engine.rayDonors=rayDonors;engine.a.shadowSize=shadowSize;
    printf("ray_donors=%d\n",rayDonors);
    traceReturn|=visible;
    engine.occlude=reflect||glass||gather||rayDirect||traceReturn||rayDonors||rayMaps;engine.gather=gather;
    printf("reflection=%d gather=%d normals=%d glass=%d\n",reflect,gather,normals,glass);engine.rayDirect=rayDirect;engine.cluster=cluster;engine.stages=stages;engine.relay=relay;
    check(shadowSize==128||shadowSize==256||shadowSize==512||shadowSize==1024,@"--shadow-size takes 128, 256, 512 or 1024");
    check(!traceReturn||(!gather&&bounce),@"--occluded requires return without --near or --gather");
    engine.layered=layered;printf("layered=%d\n",layered);
    engine.S=shadowSize;engine.a.roughSamples=roughSamples;engine.a.traceReturn=traceReturn;
    for(NSDictionary *pose in poses)engine.capacity=std::max(engine.capacity,Engine::lightCount(pose));
    printf("light_capacity=%d rough_samples=%d occluded=%d\n",engine.capacity,roughSamples,traceReturn);
    engine.init(NSBundle.mainBundle.executablePath.stringByDeletingLastPathComponent,scene);
    engine.family.compile(engine.dev,poses,engine.batches,engine.materials,engine.white,engine.vertices,engine.indices);
    if(beamSide>=0){
        check(!engine.needsDepth(),@"hard illumination must not build a shadow map");
        printf("binary_visibility=%s\n",binaryMode==3?"static-opaque":binaryMode==2?"charts":binaryMode==1?"group":"general");
        printf("point_visibility=ray-segments shadow_maps=0 primary=raster nearest=%s indirect=%s\n",
               hardware?"hardware-ties-unspecified":ceiling?"ceiling":windowLandings?"window":orderedLandings?"ordered":queryLandings?"native-candidates":"restart",
               !bounce?"disabled":surfaceBounce?"sampled-first-contact":"approximate-six-lobe-field");
        if(bounce&&!surfaceBounce)puts("Indirect interpolation has no receiver visibility guarantee and can leak light. On supported flat triangle packets try --surface-bounce 16 --donor-sky for sampled receiver visibility.");
    }
    printf("relay=%d\n",relay);
    printf("cluster=%d stages=%d exercise=%d\n",cluster,stages,exercise);
    printf("visible=%d rayDirect=%d\n",visible,rayDirect);
    printf("prune=%d play=%d\n",prune,play);
    printf("scene=%s frames=%s start=%d count=%d return=%d capture=%d window=%d validation=completion\n",scene.UTF8String,frames.UTF8String,start,count,bounce,capture,interactive);
    NSWindow *win=nil;CAMetalLayer *layer=interactive?window(engine,&win):nil;
    Edit ed;ed.pause=!play;int index=start;
    if(engine.objects.size()>1)ed.object=1;
    auto pending=dispatch_group_create();
    NSString *log=join(out,@"present.csv");
    if(interactive){
        layer.framebufferOnly=!capture;
// collective begin
        if(engine.arcs.jobs)layer.framebufferOnly=NO;
// collective end
        check([@"iteration,frame,present_s,callback_us\n" writeToFile:log atomically:YES encoding:NSUTF8StringEncoding error:nil],log);
        engine.update(poses[index],ed);
    }
    for(int i=0;i<count;i++)@autoreleasepool{
        double begin=us();
        if(exercise&&i){
            const unichar keys[]={' ','w','l',NSRightArrowFunctionKey,']','b','b','r',' '};
            NSString *key=[NSString stringWithCharacters:keys+i length:1];
            [NSApp postEvent:[NSEvent keyEventWithType:NSEventTypeKeyDown location:NSZeroPoint modifierFlags:0 timestamp:0 windowNumber:win.windowNumber context:nil characters:key charactersIgnoringModifiers:key isARepeat:NO keyCode:0] atStart:YES];
        }
        if(interactive){events(engine,ed,win);if(ed.quit)break;}
        engine.update(poses[index],ed);double updated=us();
        id<CAMetalDrawable> drawable=interactive?[layer nextDrawable]:nil;
        check(!interactive||drawable!=nil,@"no drawable");
        auto cb=engine.encode(interactive?drawable.texture:engine.target);
        if(interactive){
            check(drawable.texture.width==W&&drawable.texture.height==H,@"drawable changed native size");
            if(capture){
                auto blit=[cb blitCommandEncoder];
                [blit copyFromTexture:drawable.texture toTexture:engine.target];[blit endEncoding];
            }
            dispatch_group_enter(pending);
            [drawable addPresentedHandler:^(id<MTLDrawable> d){
                double stamp=us();
                FILE *fp=fopen(log.fileSystemRepresentation,"a");
                if(fp){fprintf(fp,"%d,%d,%.9f,%.3f\n",i,index,d.presentedTime,stamp);fclose(fp);}
                dispatch_group_leave(pending);
            }];
            [cb presentDrawable:drawable];
        }
        [cb commit];double submitted=us();[cb waitUntilCompleted];double done=us();
        check(cb.status==MTLCommandBufferStatusCompleted,cb.error.description?:@"GPU completion");
// collective begin
        if(engine.arcs.jobs)engine.reportArcs(cb);
// collective end
        check(fprintf(csv,"%d,%.3f,%.3f,%.3f,%.3f,%.6f,%d,%d,%lu,%.9f,%.6f,%.6f,%.6f,%.6f\n",index,begin,updated,submitted,done,(cb.GPUEndTime-cb.GPUStartTime)*1000,engine.draws,engine.submitted,engine.dev.currentAllocatedSize,drawable.presentedTime,engine.stageGPU[0],engine.stageGPU[1],engine.stageWall[0],engine.stageWall[1])>0,@"CSV write");
        if(i%32==0)check(!fflush(csv),@"CSV flush");
        if(engine.family.audit){
            auto c=(uint32_t*)engine.family.counts.contents;
            printf("glass_counts %d %u %u %u %u %u %u %u %u %u %u\n",index,c[0],c[1],c[2],c[3],c[4],c[5],c[6],c[7],c[8],c[9]);
            memset(c,0,40);
        }
        if(countOptics)engine.optical.collect();
        if(beamBatch)engine.beams.measure(engine.queue,engine.a,engine.batches,engine.vertices,engine.indices,engine.binary.mode&&engine.binary.mode!=3?engine.binary.tree:engine.rays,engine.hits);
        engine.beams.collect();
        if(saveDepth)engine.saveDepth(join(out,[NSString stringWithFormat:@"%06d.depth",index]));
        if(capture&&(!selected.count||[selected containsIndex:index]))save(engine.target,join(out,[NSString stringWithFormat:@"%06d.png",interactive?i:index]));
        if(!interactive||!ed.pause)index=(index+1)%poses.count;
    }
    if(interactive){
        double until=us()+1000000;
        while(dispatch_group_wait(pending,DISPATCH_TIME_NOW)&&us()<until)
            [NSRunLoop.currentRunLoop runUntilDate:[NSDate dateWithTimeIntervalSinceNow:.005]];
        printf("pending_callbacks=%d\n",dispatch_group_wait(pending,DISPATCH_TIME_NOW)!=0);
    }
    if(weights.count){
        // Last completed field, direction-major RGBA16F. Diagnostics only.
        NSUInteger n=weights.res,bytes=8*n*n*n;
        NSMutableData *dump=[NSMutableData dataWithLength:6*bytes];
        for(int j=0;j<6;j++)
            [engine.fields[j] getBytes:static_cast<unsigned char*>(dump.mutableBytes)+j*bytes
                bytesPerRow:n*8 bytesPerImage:n*n*8 fromRegion:MTLRegionMake3D(0,0,0,n,n,n)
                mipmapLevel:0 slice:0];
        check([dump writeToFile:join(out,@"weighted.f16") atomically:YES],@"weighted field dump");
        auto c=static_cast<const uint32_t*>(engine.weighted.counts.contents);
        if(weights.receiver)printf("primary_reads=%u primary_withheld=%u secondary_reads=%u secondary_withheld=%u\n",c[4],c[5],c[6],c[7]);
        if(weights.any)printf("angular_masks=%u angular_disagreements=%u\n",c[8],c[9]);
        printf("weighted_hits=%u nonzero=%u slopes=%u radiance=%u\n",c[0],c[1],c[2],c[3]);
    }
    engine.beams.report();engine.charts.report(out);engine.optical.report(out);
    check(!fclose(csv),@"CSV close");struct rusage ru{};getrusage(RUSAGE_SELF,&ru);
    printf("end_us=%.3f maxrss_bytes=%ld\n",us(),ru.ru_maxrss);
    return 0;
}}
static CAMetalLayer *window(Engine &e,NSWindow **out){
    [NSApplication sharedApplication];[NSApp setActivationPolicy:NSApplicationActivationPolicyRegular];[NSApp finishLaunching];
    NSWindow *w=[[NSWindow alloc]initWithContentRect:NSMakeRect(0,0,1152,648) styleMask:NSWindowStyleMaskTitled|NSWindowStyleMaskClosable|NSWindowStyleMaskResizable|NSWindowStyleMaskMiniaturizable backing:NSBackingStoreBuffered defer:NO];
    w.releasedWhenClosed=NO;w.contentAspectRatio=NSMakeSize(16,9);
    CAMetalLayer *layer=[CAMetalLayer layer];layer.device=e.dev;layer.pixelFormat=color;
    auto cs=CGColorSpaceCreateWithName(kCGColorSpaceSRGB);layer.colorspace=cs;CGColorSpaceRelease(cs);
    w.contentView.wantsLayer=YES;w.contentView.layer=layer;layer.drawableSize=CGSizeMake(W,H);
    [w center];[w makeKeyAndOrderFront:nil];[NSApp activateIgnoringOtherApps:YES];*out=w;return layer;
}
static void events(Engine &e,Edit &ed,NSWindow *w){
    NSEvent *ev;
    while((ev=[NSApp nextEventMatchingMask:NSEventMaskAny untilDate:NSDate.distantPast inMode:NSDefaultRunLoopMode dequeue:YES])){
        if(ev.type==NSEventTypeLeftMouseDragged){ed.yaw-=ev.deltaX*.004;ed.pitch-=ev.deltaY*.004;continue;}
        if(ev.type!=NSEventTypeKeyDown){[NSApp sendEvent:ev];continue;}
        NSString *s=ev.charactersIgnoringModifiers.lowercaseString;if(!s.length)continue;
        float step=(ev.modifierFlags&NSEventModifierFlagShift)?.25f:.05f;
        float3 r=normalize(e.a.right.xyz),f=e.a.forward.xyz,u={0,1,0};
        if(!std::isfinite(r.x)){r={1,0,0};f={0,0,-1};}
        switch([s characterAtIndex:0]){
            case 27:ed.quit=true;break;
            case ' ':ed.pause=!ed.pause;break;
            case 'b':e.bounce=!e.bounce;break;
            case 'r':ed=Edit{};break;
            case 'w':ed.camera+=f*step;break;case 's':ed.camera-=f*step;break;
            case 'd':ed.camera+=r*step;break;case 'a':ed.camera-=r*step;break;
            case 'e':ed.camera+=u*step;break;case 'q':ed.camera-=u*step;break;
            case 'n':ed.light=(ed.light+1)%e.a.lightCount;break;
            case '1':ed.light=0;break;case '2':ed.light=1;break;
            case 'i':ed.lamp[ed.light]+=f*step;break;case 'k':ed.lamp[ed.light]-=f*step;break;
            case 'l':ed.lamp[ed.light]+=r*step;break;case 'j':ed.lamp[ed.light]-=r*step;break;
            case 'o':ed.lamp[ed.light]+=u*step;break;case 'p':ed.lamp[ed.light]-=u*step;break;
            case '\t':ed.object=(ed.object+1)%e.objects.size();break;
            case NSUpArrowFunctionKey:ed.changes[e.objects[ed.object]].mesh+=f*step;break;case NSDownArrowFunctionKey:ed.changes[e.objects[ed.object]].mesh-=f*step;break;
            case NSRightArrowFunctionKey:ed.changes[e.objects[ed.object]].mesh+=r*step;break;case NSLeftArrowFunctionKey:ed.changes[e.objects[ed.object]].mesh-=r*step;break;
            case ',':ed.changes[e.objects[ed.object]].mesh-=u*step;break;case '.':ed.changes[e.objects[ed.object]].mesh+=u*step;break;
            case '[':ed.changes[e.objects[ed.object]].finish-=.05f;break;case ']':ed.changes[e.objects[ed.object]].finish+=.05f;break;
        }
    }
    if(!w.visible&&!w.miniaturized)ed.quit=true;
    CAMetalLayer *layer=(CAMetalLayer*)w.contentView.layer;
    if(!CGSizeEqualToSize(layer.drawableSize,CGSizeMake(W,H)))layer.drawableSize=CGSizeMake(W,H);
    w.title=[NSString stringWithFormat:@"Aspect World   •   %@   •   %@   •   light %d   •   object %d   •   roughness %+.2f   •   Esc exits",ed.pause?@"Space plays":@"Space pauses",e.bounce?@"return":@"direct",ed.light+1,e.objects[ed.object],ed.changes[e.objects[ed.object]].finish];
}

#endif
