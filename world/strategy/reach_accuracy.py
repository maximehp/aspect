"""Check both signs and randomized means on actual unresolved launches."""
from reach_compile import *
def install(e):
    count(e)
    M.edit(e,'world.metal','&511u),atlas,','&255u),atlas,')
    M.edit(e,'world.mm','        puts("end_buckets");',r'''
        unsigned n=qc[3145728];
        if(n>=32768)abort();
        auto payload=reinterpret_cast<const float4*>(qc+3145732);
        for(unsigned j=0;j<n;j++){
            printf("sample");
            for(unsigned k=0;k<15;k++){
                auto v=payload[j*15+k];
                printf(" %.9g %.9g %.9g",v.x,v.y,v.z);
            }
            puts("");
        }
        puts("end_buckets");''')
    # Restore an unaliased pointer by passing it separately.
    M.edit(e,'beams.metal','device atomic_uint *count;','device atomic_uint *count; device atomic_uint *samples;')
    M.edit(e,'world.metal','&255u),atlas,','&255u),counts+3145728,atlas,')
    M.edit(e,'beams.metal','nullptr,atlas,','nullptr,nullptr,atlas,')
    M.edit(e,D,'&m,uint count){\n    ResAxis','&m,uint count,uint salt=0){\n    ResAxis')
    M.edit(e,D,'as_type<uint>(a.origin.z)));','as_type<uint>(a.origin.z))^salt);')
    M.edit(e,D,'return resResponse<false,true>(scene,a,m,EMITTER_COUNT);',r'''
    uint key=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^as_type<uint>(a.origin.z)^light);
    if(!(key&4095u)){
        uint j=atomic_fetch_add_explicit(g.samples,1u,memory_order_relaxed);
        if(j<32768){
            device float4 *dst=reinterpret_cast<device float4*>(g.samples+4)+15*j;
            float3 mean=0,raw=0,square=0,ref[2]={0,0};
            for(uint q=0;q<2;q++){
                for(uint t=0;t<4096;t++){
                    float2 uv=sourceSite(t,4096,sourceHash(key+q*551191u+12345u));
                    ref[q]+=sourceSample(scene,g,false,a,uv)/4096.f;
                }
                dst[q]=float4(ref[q],0);
            }
            float3 fixed=integrateResidual<false,true,4>(scene,a,m,64);
            dst[2]=float4(fixed,0);
            float3 spiral=0;
            for(uint t=0;t<64;t++){
                float3 v=emitterRule[t];
                spiral+=sourceDisk(scene,a,v.x,sqrt(v.x)*(v.y*a.X+v.z*a.Y))/64.f;
            }
            dst[3]=float4(spiral,0);
            for(uint q=0;q<16;q++){
                uint salt=sourceHash(99299u+q*441113u);
                float3 x=integrateResidual<false,true,4>(scene,a,m,64,salt);
                float3 y=integrateResidual<false,false,4>(scene,a,m,64,salt);
                mean+=x;raw+=y;square+=x*x;
            }
            dst[4]=float4(mean/16,0);dst[5]=float4(raw/16,0);dst[6]=float4(square/16,0);
            dst[7]=float4(integrateResidual<false,false,4>(scene,a,m,64),0);
            for(uint q=0;q<3;q++)dst[8+q]=float4(integrateResidual<false,true,4>(scene,a,m,16u<<(2*q)),0);
            uint dark=0,visible=0,falseDark=0;for(uint t=0;t<256;t++){float2 uv=sourceSite(t,256,sourceHash(key+173u));float phi=uv.y*(2*M_PI_F);float3 w,v=sourceSegment(a,uv.x,sqrt(uv.x)*(cos(phi)*a.X+sin(phi)*a.Y),w);bool covered=domainDark(m,v),lit=bandClear(scene,a.count,a.origin,v);dark+=covered;visible+=lit;falseDark+=covered&&lit;}dst[11]=float4(dark,visible,falseDark,0);
            dst[12]=float4(a.origin,0);
            for(uint q=0;q<2;q++){
                SourceCap base=a;
                float3 y=0;
                for(uint k=0;k<16;k++)y+=sourceSample(scene,g,false,base,sourceSite(k,16,sourceHash(key+q*461913u+121u)));
                dst[13+q]=float4(y/16,0);
            }
        }
    }
    return 0;''')
    M.cached_build(['sh',e/'build.sh'],check=True)
def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=('town','second'));p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    p.add_argument('--variant',default='tr')
    a=p.parse_args();M.setup(d,a.scene,['N64'],a.src)
    f=run.load(d/'track.json');run.put(d/'pair.json',[f[0],f[6]])
    e=d/'engine';patch(e,a.variant);install(e)
    out=launch(d,e,'result')
    rows=np.array([s.split()[1:] for s in out.splitlines() if s.startswith('sample ')],dtype=float).reshape(-1,15,3)
    need(len(rows)>0 and np.isfinite(rows).all(),'empty or nonfinite')
    ref=.5*(rows[:,0]+rows[:,1]);rms=lambda q:np.sqrt(np.mean(q*q))
    log('jobs',len(rows),'split',rms((rows[:,0]-rows[:,1])*.5),'both zero',np.all(ref==0,axis=1).sum())
    for j in [2,3,4,5,7,8,9,10]:
        v=rows[:,j];error=v-ref
        log('row',j,'RMS peak signed negatives missed added',rms(error),abs(error).max(),error.mean(),np.any(v<0,axis=1).sum(),((v.max(1)<=0)&(ref.max(1)>0)).sum(),((v.max(1)>0)&(ref.max(1)==0)).sum())
    h=rows[:,11];log('predictor dark mixed, all, empty, actual mixed, both mixed, falseDark',((h[:,0]>0)&(h[:,0]<256)).sum(),(h[:,0]==256).sum(),(h[:,0]==0).sum(),((h[:,1]>0)&(h[:,1]<256)).sum(),((h[:,:2].min(1)>0)&(h[:,:2].max(1)<256)).sum(),h[:,2].sum())
    delta=rows[:,2]-rows[:,7]
    log('moment correction min max rms',delta.min(),delta.max(),rms(delta),'single estimated SD',np.sqrt(np.maximum(rows[:,6]-rows[:,4]**2,0).mean()))
if __name__=='__main__':sys.exit(scratch.managed(main))
