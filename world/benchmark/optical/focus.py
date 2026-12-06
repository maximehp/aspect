"""Build-source transform for discarded two-tier depth screening in fresh scratch only."""
import shutil
from pathlib import Path
import sys
p=Path(sys.argv[1])
shrink=.5
cone=.45
p.mkdir()
for f in (Path(__file__).resolve().parents[2]/'engine').iterdir():
 if f.suffix in ('.mm','.h','.metal','.sh'):
  shutil.copyfile(f,p/f.name)
def apply(file,*pairs):
 s=(p/file).read_text()
 for a,b in pairs:
  if a not in s: raise ValueError('Check modified shader or host interface: '+a)
  s=s.replace(a,b)
 (p/file).write_text(s)
apply('world.mm',('texture(depth,S,S,6*capacity)','texture(depth,S,S,7*capacity)'),('pass.renderTargetArrayLength=6*a.lightCount;\n        auto z','pass.renderTargetArrayLength=7*a.lightCount;\n        auto z'),('vertexCount:3 instanceCount:6*a.lightCount','vertexCount:3 instanceCount:7*a.lightCount'))
apply('world.metal',('float visibility(','''
#define BASE_SIZE '''+str(shrink)+'''f
#define CONE '''+str(cone)+'''f
float3x3 focusBasis(constant Frame &a,uint i){
    float3 v=a.eye.xyz-a.light[i].xyz;
    float3 n=length_squared(v)>1e-10f?normalize(v+.35f*length(v)*a.forward.xyz):a.forward.xyz;
    float3 axis=abs(n.y)>.96f?float3(1,0,0):float3(0,1,0);
    float3 r=normalize(cross(axis,n));
    return float3x3(r,cross(n,r),n);
}
float focused(depth2d_array<float> z,float3 d,uint i,float cosine,constant Frame &a){
    float size=z.get_width();
    float slope=sqrt(saturate(1-cosine*cosine))/max(cosine,.12f);
    float3 p=d*focusBasis(a,i);
    float blend=saturate(9.0f*(1-max(abs(p.x),abs(p.y))/(CONE*max(p.z,1e-8f))));
    if(p.z<=0)blend=0;
    float detail=0;
    if(blend>0){
        float2 uv=p.xy/(CONE*p.z)*float2(.5f,-.5f)+.5f;
        detail=z.sample_compare(pcf,uv,7*i+6,NEAR_Z*(1+(.35f+1.8f*slope)*CONE/size)/p.z);
        if(blend>=1)return detail;
    }
    float3 h=abs(d);
    uint k=h.x>=max(h.y,h.z)?0:(h.y>=h.z?1:2);
    uint f=2*k+uint(d[k]<0);
    float3 q=localDir(d,f);
    float2 uv=q.xy/q.z*float2(.5f,-.5f)+.5f;
    float step=.5f/size;
    float wide=z.sample_compare(pcf,clamp(uv*BASE_SIZE,step,BASE_SIZE-step),7*i+f,
        NEAR_Z*(1+(.35f+1.8f*slope)/(BASE_SIZE*size))/q.z);
    return mix(wide,detail,blend);
}
float visibility('''),('visibility(z,-d,i,nl)','focused(z,-d,i,nl,a)'))
apply('raymaps.metal',('if(footprint){','if(false){'),('uint f=pixel.face%6;','uint f=pixel.face%7; bool fine=f==6; float span=fine?1.0f:BASE_SIZE; if(any(pixel.clip.xy>=span*a.shadowSize))return {0};'),('2.0f/a.shadowSize','2.0f/(span*a.shadowSize)'),('d=worldDir(xy,f),origin=a.light[pixel.face/6].xyz','d=fine?focusBasis(a,pixel.face/7)*float3(xy*CONE,1):worldDir(xy,f),origin=a.light[pixel.face/7].xyz'))
# Camera following is an explicit negative control only. By default the
# angular address of every depth sample is fixed for the packet, even when
# starting in the middle. Rebuild depths at the current light each frame.
apply('world.mm',('for(int f=0;f<6*a.lightCount;f++){\n            auto cb','for(int f=0;f<7*a.lightCount;f++){\n            auto cb'))
if '--camera' not in sys.argv:
 apply('shared.h',('ambient,tint,lo,extent;', 'ambient,tint,lo,extent,axis[MAX_LIGHTS];'))
 apply('world.mm',('engine.init(NSBundle.mainBundle.executablePath.stringByDeletingLastPathComponent,scene);','''engine.init(NSBundle.mainBundle.executablePath.stringByDeletingLastPathComponent,scene);
    // Estimate receiver directions once. A draw ball subtending a large
    // solid angle gets more weight. This is sensitive to draw subdivision.
    engine.update(poses[0],Edit{});
    for(int i=0;i<MAX_LIGHTS;i++){
        float3 sum={};
        if(i<engine.a.lightCount)for(auto &b:engine.batches){
            float3 d=(b.lo+b.hi)*.5f+b.d.offset.xyz-engine.a.light[i].xyz;
            float r2=length_squared((b.hi-b.lo)*.5f),d2=length_squared(d);
            if(d2>1e-12f)sum+=normalize(d)*(r2/(r2+d2));
        }
        engine.a.axis[i]=v4(length_squared(sum)>1e-10f?normalize(sum):float3{0,0,1});
    }'''))
 apply('world.metal',('#define CONE 0.45f','#define CONE 0.72f'),('''    float3 v=a.eye.xyz-a.light[i].xyz;
    float3 n=length_squared(v)>1e-10f?normalize(v+.35f*length(v)*a.forward.xyz):a.forward.xyz;''','''    float3 n=a.axis[i].xyz;'''))
# Other paths still index six layers. Never expose those combinations.
apply('world.mm',('engine.init(NSBundle.mainBundle.executablePath.stringByDeletingLastPathComponent,scene);','''check(engine.queryMaps&&engine.rayDonors&&!engine.planeShadow&&!engine.rayDirect&&!engine.gather,@"focus screen requires --query-maps and traced donors without gather or direct-ray overrides");
    engine.init(NSBundle.mainBundle.executablePath.stringByDeletingLastPathComponent,scene);'''))
