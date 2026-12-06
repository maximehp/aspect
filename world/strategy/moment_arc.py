"""Compact admitted replay. Every mode consumes exactly the same prepared inputs."""
import sys
sys.dont_write_bytecode=True
import re,csv
from moment import np,need,log,run,shutil,aperture_replay,here,flags,subprocess
jobs=[('serial'+name,f'evaluateJob<{i}>') for i,name in enumerate(['S','N','Trig','A','Unchecked','E','Ref1','Ref2'])]
jobs.extend((name+'64',f'parallelJob<{i}>') for i,name in enumerate(['S','N','Trig','A']))
jobs.extend(('S'+str(n),f'longRule<{n},0>') for n in [128,256,512,1024,2048,4096,8192,16384])
jobs.extend(('Ref'+str(i),f'longRule<16384,{i}>') for i in [1,2])
for n in (8,16,32,64,128,256):
    if n!=64:
        jobs.extend([('N'+str(n),f'ringRule<{n},false>'),('Trig'+str(n),f'parallelArc<false,true>')])
    jobs.append(('Band'+str(n),f'ringRule<{n},true>'))
for shift in (1,2):
    for n in (1024,2048,4096,8192):
        jobs.append((f'Sobol{shift}_{n}',f'sobol<{n},{shift}>'))
jobs.append(('Scale','scale'))
K=len(jobs)
order=[i for i,(name,_) in enumerate(jobs) if 'Ref' not in name and name!='Scale']
sequence=order+order[::-1]
def install(d,extend=None):
    def change(edit):
        # The existing replay scratch allocation holds a counter followed
        # by aligned payloads. No captured job survives a benchmark call.
        p=d/'finite.metal'
        s=p.read_text()
        i=s.index('    if(g.record!=nullptr')
        j=s.index('    float3 d=centre-p;',i)
        s=(s[:i]+s[j:]).split('kernel void replay(')[0]
        mark='    bool inside=d2<=r2;'
        need(s.count(mark)==1,'eligible capture')
        s=s.replace(mark,'    atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(g.record)+1,1u,memory_order_relaxed);\n'+mark)
        s+='''
template<uint Mode>
inline float3 evaluateJob(instance_acceleration_structure scene,SourceCap a,
                          thread const DomainMask &m){
    if(Mode==1)return priorArc(scene,a,m);
    if(Mode==2)return arcResponse<false,true>(scene,a,m,64);
    if(Mode==3)return arcResponse<true,true>(scene,a,m,64);
    if(Mode==4)return arcResponse<true,false>(scene,a,m,64);
    if(Mode==5)return arcResponse<true,true>(scene,a,m,8);
    float3 sum=0;
    uint seed=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^
                         sourceHash(as_type<uint>(a.origin.z))^(Mode==6?915119u:2738791u));
    uint n=Mode==0?64:1024;
    for(uint j=0;j<n;j++){
        float3 t=emitterRule[j%64];
        if(Mode!=0){
            float2 uv=sourceSite(j,n,seed);
            float phi=uv.y*(2*M_PI_F);
            t=float3(uv.x,cos(phi),sin(phi));
        }
        sum+=sourceDisk(scene,a,t.x,sqrt(t.x)*(t.y*a.X+t.z*a.Y));
    }
    return sum/float(n);
}
'''
        # Post-screen execution ablation. Keep serial kernels and compare
        # matched inputs in the same launch sequence. One complete SIMD
        # group handles a job in the added four modes.
        i=s.index('template<uint Mode>')
        parallel=s[i:].replace('evaluateJob','parallelJob').replace('priorArc','parallelPrior').replace('arcResponse','parallelArc')
        parallel=parallel.replace('for(uint j=0;j<n;j++)','for(uint j=simd_prefix_exclusive_sum(1u);j<n;j+=32)')
        s+=parallel.replace('return sum/float(n);','return simd_sum(sum)/float(n);')
        s+='''
template<uint Count,uint Shift>
inline float3 sobol(instance_acceleration_structure scene,SourceCap a,
                    thread const DomainMask &m,device const float2 *angles){
    device const float4 *table=reinterpret_cast<device const float4 *>(angles+16384);
    uint seed=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^
                         sourceHash(as_type<uint>(a.origin.z))^(Shift==1?413279u:9127101u));
    float2 shift=float2(uint2(seed,sourceHash(seed+0x9e3779b9u))>>8)*0x1p-24f;
    float phi=shift.y*(2*M_PI_F);
    float c=cos(phi),s=sin(phi);
    float3 sum=0;
    for(uint j=simd_prefix_exclusive_sum(1u);j<Count;j+=32){
        float4 t=table[j];
        float q=fract(t.x+shift.x);
        sum+=sourceDisk(scene,a,q,sqrt(q)*((c*t.y-s*t.z)*a.X+(s*t.y+c*t.z)*a.Y));
    }
    return simd_sum(sum)/float(Count);
}
template<uint Count,uint Shift>
inline float3 longRule(instance_acceleration_structure scene,SourceCap a,
                       thread const DomainMask &m,device const float2 *angles){
    uint seed=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^
                         sourceHash(as_type<uint>(a.origin.z))^(Shift==1?915119u:2738791u));
    float3 sum=0;
    for(uint j=simd_prefix_exclusive_sum(1u);j<Count;j+=32){
        float q=(j+.5f)/Count;
        float2 dir=angles[j];
        if(Shift){
            float2 uv=sourceSite(j,Count,seed);
            float phi=uv.y*(2*M_PI_F);
            q=uv.x;dir=float2(cos(phi),sin(phi));
        }
        sum+=sourceDisk(scene,a,q,sqrt(q)*(dir.x*a.X+dir.y*a.Y));
    }
    return simd_sum(sum)/float(Count);
}
'''
        for k,(name,call) in enumerate(jobs):
            tid='uint i=tid;' if k<8 else 'uint i=tid/32;'
            arg=','+name[4:] if call.startswith('parallelArc') else ',angles' if k>=12 else ''
            expr='float3(1)' if name=='Scale' else f'{call}(scene,p.a,p.m{arg})'
            store='' if k<8 else 'if((tid&31u)==0u)'
            s+=f'''
kernel void replay{k}(uint tid [[thread_position_in_grid]],constant Frame &frame [[buffer(0)]],
 device float4 *records [[buffer(1)]],device float4 *out [[buffer(2)]],
 instance_acceleration_structure scene [[buffer(3)]],device const float2 *angles [[buffer(9)]] ){{
    {tid}
    MomentJob p=reinterpret_cast<device MomentJob *>(records+4)[i];
    float3 v={expr};
    float3 scale=frame.power[p.light].rgb*(2*invPi/(p.a.d2*(2-p.a.cap)));
    {store}out[{k}*262144+i]=float4(v*scale,1);
}}
'''
        p.write_text(s)
        p=d/'domain.metal';s=p.read_text()
        i=s.index('inline float3 domainResponse(')
        j=s.index('#if SOURCE_METHOD==32\n    if(!shape',i)
        # Keep this helper independent of the renderer execution order.
        # Only the method-36, shape-2 branch survives specialization.
        k=s.index('    return sum/float(EMITTER_COUNT);\n}',j)+len('    return sum/float(EMITTER_COUNT);\n}')
        before=s[:i]+'''struct MomentJob {SourceCap a;DomainMask m;uint light;};
inline float3 priorArc(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m){
    uint shape=2;
'''+s[j:k]+'\n'
        arc=s[s.index('template<bool Fast,bool Verify,int Limit>'):i]
        arc=arc.replace('integrateArc','parallelIntegral').replace('arcResponse','parallelArc')
        arc=arc.replace('for(uint j=0;j<count;j++)','for(uint j=simd_prefix_exclusive_sum(1u);j<count;j+=32)')
        arc=arc.replace('momentValue(a,moment)+correction','momentValue(a,simd_sum(moment))+simd_sum(correction)')
        prior=before[before.index('inline float3 priorArc('):].replace('priorArc','parallelPrior')
        prior=prior.replace('for(uint j=0;j<EMITTER_COUNT;j++)','for(uint j=simd_prefix_exclusive_sum(1u);j<EMITTER_COUNT;j+=32)')
        prior=prior.replace('return sum/float(EMITTER_COUNT);','return simd_sum(sum)/float(EMITTER_COUNT);')
        ring=prior.replace('inline float3 parallelPrior(', 'template<uint Count,bool Band> inline float3 ringRule(')
        ring=ring.replace('thread const DomainMask &m){','thread const DomainMask &m,device const float2 *angles){')
        ring=ring.replace('EMITTER_COUNT','Count').replace('float3 rule=emitterRule[j];','float3 rule=float3((j+.5f)/Count,angles[j]);')
        ring=ring.replace('bool simple=m.size==1||(m.size==2&&m.truth==0xeeee);','bool simple=!Band&&(m.size==1||(m.size==2&&m.truth==0xeeee));')
        need('!Band' in ring,'general band control')
        p.write_text(before+arc+prior+ring+s[i:j]+'''
    if(arcEligible(a,radius,shape)){
        device atomic_uint *stats=reinterpret_cast<device atomic_uint *>(g.record);
        atomic_fetch_add_explicit(stats+2,1u,memory_order_relaxed);
        atomic_fetch_add_explicit(stats+3+m.size,1u,memory_order_relaxed);
        atomic_store_explicit(stats+8,uint(sizeof(MomentJob)),memory_order_relaxed);
        uint hash=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^
                             sourceHash(as_type<uint>(a.origin.z))^light);
        if((hash&15u)==0u){
            atomic_fetch_add_explicit(stats+9+m.size,1u,memory_order_relaxed);
            uint i=atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(g.record),1u,memory_order_relaxed);
            if(i<262144u){
                MomentJob job={a,m,light};
                reinterpret_cast<device MomentJob *>(g.record+4)[i]=job;
            }
        }
    }
'''+s[j:])
        edit('world.metal','BeamReader beams={slot,','BeamReader beams={records,')
        edit('world.mm','1920*1088*16 options:',f'{K}*262144*16 options:')
        edit('world.mm','id<MTLComputePipelineState> play;', f'id<MTLBuffer> angles;id<MTLComputePipelineState> play[{K}];')
        edit('world.mm','play=compute(@"replay");','''angles=[dev newBufferWithLength:16384*8+8192*16 options:MTLResourceStorageModeShared];
        check(angles!=nil,@"angle table");
        auto angle=(float*)angles.contents;
        // First two Sobol dimensions. Gray-code traversal with direction
        // numerators from base two and the primitive polynomial x+1.
        unsigned sobolDirections[32];sobolDirections[0]=1u<<31;
        for(int i=1;i<32;i++)sobolDirections[i]=sobolDirections[i-1]^(sobolDirections[i-1]>>1);
        unsigned a0=0,a1=0;
        for(int j=0;j<8192;j++){
            auto q=angle+2*16384+j*4;
            double phi=2*M_PI*ldexp(double(a1),-32);
            q[0]=ldexp(double(a0),-32);q[1]=cos(phi);q[2]=sin(phi);q[3]=0;
            int t=__builtin_ctz(j+1);a0^=1u<<(31-t);a1^=sobolDirections[t];
        }
        for(int j=0;j<16384;j++){double x=2*M_PI*(j+.5)*.6180339887498948482;angle[j*2]=cos(x);angle[j*2+1]=sin(x);}
        '''+f'for(int j=0;j<{K};j++)play[j]=compute([NSString stringWithFormat:@"replay%d",j]);')
        edit('world.mm','void replay(bool rebuild){','''void replay(int mode){
        bool rebuild=false;
        unsigned count=*(unsigned*)records.contents;
        check(count>0&&count<=262144,@"packed count outside allocation");
''')
        edit('world.mm','[e setComputePipelineState:play];','[e setBuffer:angles offset:0 atIndex:9];[e setComputePipelineState:play[mode]];')
        edit('world.mm','[e dispatchThreads:MTLSizeMake(1920,1088,1) threadsPerThreadgroup:MTLSizeMake(16,8,1)];','check(play[mode].threadExecutionWidth==32,@"requires width 32");[e dispatchThreads:MTLSizeMake(count*(mode<8?1:32),1,1) threadsPerThreadgroup:MTLSizeMake(mode<8?128:32,1,1)];')
        p=d/'world.mm';s=p.read_text()
        i=s.index('        auto p=(float4*)colors.contents;');j=s.index('    bool needsDepth()',i)
        p.write_text(s[:i]+'''        printf("packed %u %d %.8f\\n",count,mode,(cb.GPUEndTime-cb.GPUStartTime)*1e3);
    }
'''+s[j:])
        edit('world.mm','engine.replay(false);if(engine.aperture)engine.replay(true);','''
        for(int j=0;j<MODES;j++)engine.replay(j);
        for(int j:{SEQUENCE})engine.replay(j);
        unsigned *stats=(unsigned*)engine.records.contents;
        printf("coverage %u %u %u %u %u %u %u %u %u\\n",stats[0],stats[1],stats[2],stats[3],stats[4],stats[5],stats[6],stats[7],stats[8]);
        printf("coverage selected %u %u %u %u %u\\n",stats[9],stats[10],stats[11],stats[12],stats[13]);
        unsigned n=*stats;
        auto *values=(float4*)engine.colors.contents;
        FILE *fp=fopen("packed.bin","ab");
        check(fp!=nullptr,@"packed output");
        for(int j=0;j<MODES;j++)check(fwrite(values+j*262144,sizeof(float4),n,fp)==n,@"packed write");
        fclose(fp);
'''.replace('MODES',str(K)).replace('SEQUENCE',','.join(map(str,sequence))))
        if extend is not None:extend(d,edit)
    aperture_replay.install(d,change)

def bench(d,a):
    scene,output=a.scene,a.packed_table
    root=d/'compact';shutil.copytree(d/'engine',root)
    p=root/'domain.metal'
    mark='inline float3 domainResponse('
    fn=(here/'moment.metal').read_text().split('inline bool momentEstimate')[0]
    p.write_text(p.read_text().replace(mark,fn+(here/'moment_arc.metal').read_text()+mark))
    install(root)
    import json
    fs=run.load(d/'sphere/frames.json')
    t=d/'selected.json';t.write_text(json.dumps([fs[i] for i in (0,6)]))
    cmd=[root/'world',*flags('N64').split(),'--scene',d/'sphere/scene.json','--frames',t,'--count','2','--out',d/'packed']
    out=subprocess.check_output(cmd,cwd=d,text=True)
    for row in out.splitlines():
        if row.startswith('coverage '):log(row)
    lines=np.array(re.findall(r'^packed (\d+) (\d+) (\S+)',out,re.M),float).reshape(2,K+len(sequence),3)
    v=np.fromfile(d/'packed.bin','<f4').reshape(-1,4)
    need(np.isfinite(v).all() and (v[:,3]==1).all(),'packed values')
    n=int(lines[0,0,0])
    m=int(lines[1,0,0])
    x=np.concatenate([v[:K*n].reshape(K,n,4),v[K*n:].reshape(K,m,4)],axis=1)[:,:,:3].astype(float)
    ref=x[6:8].mean(0);split=.5*(x[6]-x[7])
    log('packed counts',n,m,'reference RMS',np.square(ref).mean()**.5,'split RMS',np.square(split).mean()**.5)
    for i in [0,1,2,3,4,5,8,9,10,11]:
        a=lines[:,K:][lines[:,K:,1]==i,2]
        delta=x[i]-ref
        log(i,'gpu ms mean,min,max',a.mean(),a.min(),a.max(),'linear RMS,bias,peak',np.square(delta).mean()**.5,delta.mean(),np.abs(delta).max(),
            'dark when both draws positive',((x[i].max(1)==0)&(x[6].max(1)>0)&(x[7].max(1)>0)).sum(),
            'positive when both dark',((x[i].max(1)>0)&(x[6].max(1)==0)&(x[7].max(1)==0)).sum(),
            'below/above mean',np.minimum(delta,0).mean(),np.maximum(delta,0).mean(),
            'negative calls',(x[i].min(1)<0).sum())
    for i in range(4):
        delta=x[i]-x[i+8]
        log('parallel difference RMS/peak',i,np.square(delta).mean()**.5,np.abs(delta).max())
    log('algebra RMS/peak',np.square(x[2]-x[3]).mean()**.5,np.abs(x[2]-x[3]).max())
    log('validation changed',np.count_nonzero((x[3]!=x[4]).any(1)))
    ids={key:i for i,(key,_) in enumerate(jobs)}
    p,q=x[ids['Ref1']],x[ids['Ref2']]
    ref=(p+q)*.5
    rms=lambda y:np.square(y).mean()**.5
    scale=x[ids['Scale']]
    need(np.min(scale)>0,'source normalization needs positive channels')
    summary=[]
    for i in order:
        mode=jobs[i][0]
        t=lines[:,K:][lines[:,K:,1]==i,2]
        err=x[i]-ref
        summary.append(dict(scene=scene,mode=mode,ms=t.mean(),minimum=t.min(),maximum=t.max(),
            rms=rms(err),bias=err.mean(),peak=np.abs(err).max(),
            lost=int(((x[i].max(1)==0)&(p.max(1)>0)&(q.max(1)>0)).sum()),
            added=int(((x[i].max(1)>0)&(p.max(1)==0)&(q.max(1)==0)).sum()),
            response=rms(err/scale),
            relative=rms(np.abs(err).sum(1)/np.maximum(ref.sum(1),.0001)),
            relative001=rms(np.abs(err).sum(1)/np.maximum(ref.sum(1),.001)),
            rms1=rms(x[i]-p),peak1=np.abs(x[i]-p).max(),rms2=rms(x[i]-q),peak2=np.abs(x[i]-q).max()))
    log('high precision',scene,'counts',n,m,'ref RMS',rms(ref),'half RMS',rms((p-q)*.5),'half peak',np.abs(p-q).max()*.5)
    if output:
        if output.exists():
            with output.open() as h:summary=[r for r in csv.DictReader(h) if r['scene']!=scene]+summary
        with output.open('w',newline='') as h:
            writer=csv.DictWriter(h,fieldnames=summary[0].keys(),lineterminator='\n')
            writer.writeheader()
            for r in summary:writer.writerow({k:format(v,'.8g') if isinstance(v,float) else v for k,v in r.items()})
    compare(summary,scene)
def compare(rows,scene):
    group=[r for r in rows if r['scene']==scene and not r['mode'].startswith('serial')]
    for target in group:
        if target['mode'].startswith('S'):continue
        wins=[]
        for suffix in ('','1','2'):
            def passes(r):return all(float(r[k])<=float(target[k]) for k in ('rms'+suffix,'peak'+suffix,'lost','added'))
            for family in ('hardware','36','other'):
                valid=[r for r in group if r!=target and ({'hardware':r['mode'].startswith('S'),'36':r['mode'].startswith('N'),'other':not r['mode'].startswith('S')}[family]) and passes(r)]
                best=min(valid,key=lambda r:float(r['ms'])) if valid else None
                wins.append('-' if not best else best['mode']+' '+format(float(best['ms'])/float(target['ms']),'.2f'))
        log('match',scene,target['mode'],*wins)
if __name__=='__main__':
    with open(sys.argv[1]) as h:rows=list(csv.DictReader(h))
    for scene in sorted(set(r['scene'] for r in rows)):compare(rows,scene)
