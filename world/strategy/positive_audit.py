"""Count original work, extra discovery and candidate calls in separate untimed builds."""
import os,shutil
from pathlib import Path
from surviving import M,run,log,np,need,path_for,launch
here=Path(__file__).parent
def patch(e,mark,hook,code):
    def after(f,x,y):M.edit(e,f,x,x+y)
    after('beams.metal','struct BeamReader {',' device atomic_uint *posCount;')
    M.edit(e,'beams.metal','BeamReader g={atlas,','BeamReader g={nullptr,atlas,')
    after('world.metal','fragment float4 shade(GradIn h [[stage_in]],',' device atomic_uint *posCount [[buffer(28)]],')
    M.edit(e,'world.metal','BeamReader beams={atlas,','BeamReader beams={posCount,atlas,')
    after('world.mm','    Texture owners;', ' id<MTLBuffer> posCount;')
    after('world.mm','            owners=texture(MTLPixelFormatR32Uint,W,H);','''
            posCount=[dev newBufferWithLength:4ull*(16+16*64*16+32768*16) options:MTLResourceStorageModeShared];
            check(posCount!=nil,@"positive audit buffer");''')
    after('world.mm','        if(resolve)[enc setFragmentTexture:owners atIndex:12];','''
        if(resolve){
            memset(posCount.contents,0,posCount.length);
            [enc setFragmentBuffer:posCount offset:0 atIndex:28];
        }''')
    after('world.mm','        engine.beams.collect();','''
        FILE *ptFile=fopen(getenv("ASPECT_POS_COUNTS"),"ab");
        check(ptFile&&fwrite(engine.posCount.contents,engine.posCount.length,1,ptFile)==1,@"count write");
        fclose(ptFile);''')
    # Only the measured H branches are called here. Reuse the actual code.
    helpers='''
inline float3 countedMaterial(thread uint3 &op,SourceCap a,float3 w){++op.z;return sourceBRDF(a,w);}
inline bool countedBand(thread uint3 &op,instance_acceleration_structure scene,float3 o,float3 v){
    op.y+=uint(length(v)>.0006f);return bandClear(scene,o,v);
}
'''
    def count(t):
        return t.replace('sourceBRDF(a,','countedMaterial(op,a,').replace('bandClear(scene,','countedBand(op,scene,').replace('pick.assume_geometry_type','++op.y;pick.assume_geometry_type')
    policy=e/'policy.metal';text=policy.read_text()
    i=text.index('inline float3 policyWarp(');j=text.index('inline float3 policyResidual(',i)
    body=count(text[i:j]).replace('policyWarp(','policyWarp(thread uint3 &op,').replace('float3 sum=0;','float3 sum=0;op.x+=32;')
    policy.write_text(text[:i]+helpers+body+text[j:])
    f=e/'domain.metal';text=f.read_text()
    i=text.index('inline uint2 headContacts(');j=text.index(mark)
    head=count(text[i:j]).replace('headContacts(','headContacts(thread uint3 &op,').replace('float3 rule=emitterRule[j],w;','++op.x;float3 rule=emitterRule[j],w;')
    t=count(text[j:]).replace(mark,'inline float3 posOld(thread uint3 &op,',1).replace('policyWarp(scene,','policyWarp(op,scene,').replace('headContacts(scene,','headContacts(op,scene,')
    t=t.replace('        float3 rule=emitterRule[j];','        ++op.x;float3 rule=emitterRule[j];')
    t=t.replace('if(g.primaryClear&&shape==1&&clearIntegral(a,radius,clearResult))return clearResult;',
                'if(g.primaryClear&&shape==1&&clearIntegral(a,radius,clearResult)){++op.z;return clearResult;}')
    f.write_text(text[:i]+head+code+t+(here/'positive_audit.metal').read_text())
    M.cached_build(['sh',e/'build.sh'],check=True)

def measure(d,k):
    from positive_world import patch
    e=d/('count'+k);shutil.copytree(d/'learnH',e);patch(e,k,True)
    out=d/'counter.bin';os.environ['ASPECT_POS_COUNTS']=str(out)
    launch(d,e,k,'audit'+k,2)
    u=np.fromfile(out,'u4').reshape(2,-1);out.unlink()
    need(u.shape[1]==16+16*64*16+32768*16 and max(u[:,0])<=32768,'audit overflow')
    t=u[:,16:16+16*64*16].reshape(2,16,64,16).sum((0,2))
    for i,v in enumerate(t):
        if v[0]:log(k,'group',i,*map(int,v))
    samples=[]
    for v,f in zip(u,run.load(d/'track.json')):
        x=v[16+16*64*16:].view('f4').reshape(-1,4,4)[:v[0]].astype(float)
        power=np.array([l['power'] for l in f['lights']])[x[:,0,3].astype(int)]
        x[:,:,:3]*=power[:,None,:]*x[:,3:,3:]
        samples.append(x)
    a=np.concatenate(samples);need(np.isfinite(a).all(),'invalid samples')
    for route in (0,1,2,3,8,12,13,14,15):
        x=a if not route else a[a[:,1,3]==route]
        if not len(x):continue
        ref=x[:,2:,:3].mean(1);rms=lambda v:float(np.sqrt(np.mean(v*v)))
        log(k,'split',route,len(x),rms(.5*(x[:,2,:3]-x[:,3,:3])))
        for label,y in zip(('H',k),(x[:,0,:3],x[:,1,:3])):
            err=y-ref
            log(label,'RGB',rms(err),abs(err).max(),err.mean(),'lost,added,negative',
                np.count_nonzero((ref.max(1)>0)&(y.max(1)<=0)),np.count_nonzero((ref.max(1)==0)&(y.max(1)>0)),np.count_nonzero(y.min(1)<0))
