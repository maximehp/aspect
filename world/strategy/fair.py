"""Matched conditional angular operation comparison. See FAIR.md and FAIR_PROTOCOL.md."""
import sys
sys.dont_write_bytecode=True
import argparse,csv,json,re
from pathlib import Path
import moment as h, moment_arc as q, occupied
from moment import np,need,run,subprocess,log,scratch

def modes(smoke):
    # First twelve entries preserve the established replay launch layout.
    jobs=q.jobs[:12].copy()
    for n in ([32] if smoke else [8,16,32,64,128,256]):
        if n!=64:
            jobs.extend([(f'N{n}',f'ringRule<{n},false>'),(f'Trig{n}','parallelArc<false,true>')])
        jobs.extend([(f'Band{n}',f'ringRule<{n},true>'),(f'Warp{n}',f'inverseRule<{n},true>'),
                     (f'Edge{n}',f'boundary<4,{n},false,false>'),
                     (f'Pair{n}',f'pairedRule<{n}>'),(f'CV{n}',f'corrected<{n}>')])
    for n in ([64] if smoke else [256,1024,4096,8192]):
        jobs.extend([(f'Hardware{n}',f'longRule<{n},0>'),(f'Mask{n}',f'maskedRule<{n}>')])
    jobs.extend([('Coarse','boundary<1,0,false,false>'),('Closed','boundary<4,0,true,false>'),
                 ('Contour','boundary<4,0,false,false>'),('Closed32','boundary<4,32,true,false>'),
                 ('Trace32','boundary<4,32,false,true>'),('Fine','boundary<6,0,false,false>'),
                 ('Ref1','longRule<16384,1>'),('Ref2','longRule<16384,2>'),
                 ('Deep1','deeper<1>'),('Deep2','deeper<2>'),('Status','fairStatus'),('Scale','scale')])
    jobs.extend([(f'Fan{p}{r}_{c}',f'fanRule<{p},{r},{c}>')
                 for p,r,c in [(1,1,32),(2,2,32),(4,2,0),(4,2,8),(4,2,32),(4,2,64),(6,3,64)]])
    jobs.extend([(f'Zone{p}{r}_{c}',f'zoneRule<{p},{r},{c}>')
                 for p,r,c in [(1,1,8),(2,2,8),(4,0,8),(4,2,8),(4,2,32),(6,3,32)]])
    jobs.extend([('Away1','outside<1>'),('Away2','outside<2>')])
    return jobs

def donor(d,edit,spec):
    p=d/'finite.metal';s=p.read_text()
    i=s.index('kernel void replay0(')
    body=s[i:];s=s[:i]+(h.here/'fair_donor.metal').read_text()
    for k,(label,fn) in enumerate(q.jobs):
        chunk=body[body.index(f'kernel void replay{k}('):].split('\n}',1)[0]
        chunk=chunk.replace('device const float2 *angles [[buffer(9)]]',
            'device const Vertex *vtx [[buffer(5)]],device const uint *ix [[buffer(6)]],device const uint *starts [[buffer(7)]],device const HitBatch *b [[buffer(8)]]')
        if k<8 or label in ('Scale','Status'):
            s+=chunk.split('    float3 v=')[0]+('' if k<8 else 'if((tid&31u)==0u)')+f'    out[{k}*262144+i]=float4(1);\n}}\n'
            continue
        chunk=chunk[:chunk.index('    float3 v=')]+f"""
    {'p.a.diffuse=0;' if spec else ''}
    float3 v={fn}(scene,frame,vtx,ix,starts,b,p.a,p.m);
    if((tid&31u)==0u)out[{k}*262144+i]=float4(v*(2*p.a.cap),1);
}}
"""
        s+=chunk
    p.write_text(s)
    edit('world.mm','[e setBuffer:angles offset:0 atIndex:9];','for(Texture t in hits.textures)[e useResource:t usage:MTLResourceUsageRead];')
    edit('domain.metal','if((hash&15u)==0u){','if((hash&255u)==0u){')

def setup(d,args):
    if args.scene=='sponza':
        import external_ray
        external_ray.packet(d,args.scene,False,args.packet)
        h.build(d/'engine',args.src)
        h.f.domain_ids['N']=36
    else:h.setup(d,args.scene,['N64'],args.src)
    root=d/'engine'
    mark='inline float3 domainResponse('
    fn=(h.here/'moment.metal').read_text().split('inline bool momentEstimate')[0]
    arc=(h.here/'moment_arc.metal').read_text()
    h.edit(root,'domain.metal',mark,fn+arc+mark)
    q.jobs=modes(args.smoke);q.K=len(q.jobs)
    if args.family=='issue':
        q.jobs=q.jobs[:12]+[(n,k) for n,k in q.jobs if n in ('Deep1','Deep2','Scale')]+[
            ('Snap42_8','snapRule<4,2,8>'),('Nom','disputedPart<false>'),('Residual','disputedPart<true>')]
        q.K=len(q.jobs)
    if args.family=='snap':
        keep=['Hardware4096','Hardware8192','Band64','Warp64','Warp128','Pair64','N128','Trig128',
              'Zone22_8','Zone42_8','Zone63_32','Deep1','Deep2','Ref1','Ref2','Scale']
        q.jobs=q.jobs[:12]+[(n,k) for n,k in q.jobs if n in keep]+[('Status','snapStatus')]
        q.jobs.extend([(f'Snap{p}{r}_{c}',f'snapRule<{p},{r},{c}>')
                       for p,r,c in [(2,2,8),(4,2,8),(4,2,32),(6,3,32),(6,3,128)]])
        q.K=len(q.jobs)
    if args.family in ('window','gloss'):
        q.jobs=q.jobs[:8]+[(tag+str(n),f'windowRule<{n},{i}>') for n in (16,64,256,1024) for i,tag in [(0,'Full'),(1,'Inverse')]]
        q.jobs.extend([('One','windowRule<64,3>'),('Ref1','windowRule<2048,0>'),('Ref2','windowRule<2048,4>'),
                       ('Deep1','windowRule<8192,0>'),('Deep2','windowRule<8192,4>'),('Scale','scale'),('Status','fairStatus')])
        q.K=len(q.jobs)
    q.order=[i for i,(name,_) in enumerate(q.jobs) if i>=8 and not name.startswith(('Ref','Deep','Scale','Status','Away'))]
    q.sequence=q.order+q.order[::-1]
    def extend(d,edit):
        edit('world.mm','16384*8+8192*16 options:','65536*8+8192*16 options:')
        edit('world.mm','for(int j=0;j<16384;j++){double x=','for(int j=0;j<65536;j++){double x=')
        domain=(d/'domain.metal').read_text()
        pair=domain[domain.index('inline float2 splitArc('):domain.index('inline bool bandClear(')]
        pair=pair.replace('splitArc(','pairedSplit(').replace('thread float3 &w,thread float3 &test','thread float3 &w,thread float3 &v,thread float3 &test')
        pair=pair.replace('float y=bandDraw','bandDraw(a,z,s,fract(u+.5f),cut,n,open,clearMass,v);float y=bandDraw')
        edit('finite.metal','kernel void replay0(',pair+(h.here/'fair.metal').read_text()+'\nkernel void replay0(')
        # Retain inputs briefly for an independent double check. Layout
        # is verified before numerical use. Never used in paid timings.
        edit('world.mm','        engine.beams.collect();','''
        fp=fopen("jobs.bin","ab");
        check(fp&&fwrite((char*)engine.records.contents+64,stats[8],n,fp)==n,@"job write");
        fclose(fp);
        engine.beams.collect();''')
        if args.family in ('window','gloss'):donor(d,edit,args.family=='gloss')
        if args.scene=='sponza':
            edit('domain.metal','if((hash&15u)==0u){','if((hash&255u)==0u){')
        if args.family=='secondary':
            # Physical-cell IDs are zero for unresolved hits or strictly
            # above the 240x135 primary block. Collect only donor queries.
            edit('finite.metal','    atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(g.record)+1,1u,memory_order_relaxed);',
                 '    if(g.domainId==0||g.domainId>32400)atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(g.record)+1,1u,memory_order_relaxed);')
            edit('domain.metal','if(arcEligible(a,radius,shape)){','if(g.domainId>32400&&arcEligible(a,radius,shape)){')
            edit('domain.metal','if((hash&15u)==0u){','if((hash&63u)==0u){')
        if args.family=='diffuse':
            p=d/'source.metal';s=p.read_text()
            i=s.index('    float3 H=normalize(a.V+w);')
            j=s.index('}',i)
            p.write_text(s[:i]+'    return nl*a.diffuse;\n'+s[j:])
        if args.family=='specular':
            # Same measured launches and aperture. Drop only the diffuse
            # lobe in replay, retaining actual GGX parameters and direction.
            p=d/'finite.metal';s=p.read_text();t='MomentJob p=reinterpret_cast<device MomentJob *>(records+4)[i];'
            need(s.count(t)==q.K,'specular replay');p.write_text(s.replace(t,t+'p.a.diffuse=0;'))
        for f in ['world.mm','domain.metal','finite.metal']:
            p=d/f;s=p.read_text();p.write_text(s.replace('262144','32768'))
    q.install(root,extend)

def independent(d,n,a,x,ids):
    import os
    jobs=[]
    p=(x[ids['Deep1']]+x[ids['Deep2']])*.5
    groups=[[],[]]
    for pose,lo,hi in [(0,0,n),(1 if len(run.load(d/'sphere/frames.json'))==4 else 6,n,len(a))]:
        v=np.arange(lo,hi)
        ix=v[np.lexsort((a[v,68].view('u4'),a[v,38],a[v,37],a[v,36]))]
        groups[0].extend(ix[np.linspace(0,len(ix)-1,6,dtype=int)])
        for key in ['Trig64','Contour','Fan42_32','Warp64','Zone42_8','Snap42_8']:
            if key not in ids:continue
            groups[1].append(v[np.argmax(abs(x[ids[key],v]-p[v]).max(1))])
        for j in sorted(set(groups[0]+groups[1])):
            if lo<=j<hi:
                row=a[j,:47].astype(float);row[[3,7,11,15,19,23,27,31,35,39]]=0
                jobs.append([int(j),pose,row.tolist(),int(a[j,68:69].view('u4')[0])])
    if 'Snap42_8' in ids:
        import fair_check
        p=x[ids['Deep1']].max(1);r=x[ids['Deep2']].max(1)
        info=[]
        for k in ['Trig64','Zone42_8','Warp64','Snap42_8','Snap63_32']:
            y=x[ids[k]].max(1)
            for label,bad in [('added',(p==0)&(r==0)&(y>0)),('lost',(p>0)&(r>0)&(y<=0))]:
                for i in np.flatnonzero(bad):
                    pose=0 if i<n else (1 if len(run.load(d/'sphere/frames.json'))==4 else 6)
                    info.append([k,label,pose,a[i,36:39].tolist(),fair_check.integrate(a[i],24,witness=True)])
        (d/'witness.json').write_text(json.dumps(info,allow_nan=False))
    (d/'checks.json').write_text(json.dumps(jobs,allow_nan=False))
    out=subprocess.check_output([os.environ.get('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),'-b','--factory-startup','--python-exit-code','1','-P',h.here/'fair_bvh.py','--',d/'sphere'],text=True,cwd=d)
    for line in out.splitlines():
        if line.startswith('witness '):log(line)
    checks={i:np.asarray(y) for line in out.splitlines() if line.startswith('spot ') for i,*y in [json.loads(line[5:])]}
    need(len(checks)==len(jobs),'independent checks')
    p=(x[ids["Deep1"]]+x[ids["Deep2"]])*.5
    for label,selection in zip(['ranks','extrema'],groups):
        j=sorted(set(selection))
        y=np.array([checks[i] for i in j])
        rms=lambda v:np.square(v).mean()**.5
        ref=y[:,:2].mean(1);small=y[:,2:].mean(1)
        log('BVH',label,len(j),'split',rms((y[:,0]-y[:,1])/2),'smaller bias split',rms((y[:,2]-y[:,3])/2),'sensitivity',rms(ref-small))
        for name,value in [('World',p)]+[(k,x[ids[k]]) for k in ['N64','Trig64','Band64','Warp64','Contour','Closed','Edge32','Fan42_32','Fan63_64','Zone42_8','Zone63_32','Snap42_8'] if k in ids]:
            log('BVH errors',label,name,rms(value[j]-ref),abs(value[j]-ref).max(),rms(value[j]-small),abs(value[j]-small).max())

def acquire(d,args):
    setup(d,args)
    flags=(occupied.flags(46,64) if args.family=='secondary' else h.flags('N64'))+' --no-reflect --no-glass'
    fs=run.load(d/'sphere/frames.json')
    t=d/'selected.json';t.write_text(json.dumps([fs[i] for i in ((0,1) if args.scene=='sponza' else (0,6))]))
    cmd=[d/'engine/world',*flags.split(),'--scene',d/'sphere/scene.json','--frames',t,'--count','2','--out',d/'packed']
    log('flags',flags)
    out=subprocess.check_output(cmd,cwd=d,text=True)
    for row in out.splitlines():
        if row.startswith(('coverage ','primary_laws_only','ordered ','domain_compile')):log(row)
    lines=np.array(re.findall(r'^packed (\d+) (\d+) (\S+)',out,re.M),float).reshape(2,q.K+len(q.sequence),3)
    v=np.fromfile(d/'packed.bin','<f4').reshape(-1,4)
    need(np.isfinite(v).all() and (v[:,3]==1).all(),'packed values')
    n=int(lines[0,0,0]);m=int(lines[1,0,0])
    x=np.concatenate([v[:q.K*n].reshape(q.K,n,4),v[q.K*n:].reshape(q.K,m,4)],axis=1)[:,:,:3].astype(float)
    a=np.fromfile(d/'jobs.bin','<f4').reshape(n+m,-1)
    need(a.shape[1]==72,'job layout')
    if args.family=='specular':a[:,16:19]=0
    ids={name:i for i,(name,_) in enumerate(q.jobs)}
    scale=x[ids['Scale']]
    log('queue',n,m,'materials',np.percentile(a[:,46],[0,50,100]),'mask sizes',np.bincount(a[:,64].view('u4')))
    if args.family=='issue':
        import fair_check
        from collections import Counter
        bins=Counter()
        v=x[ids['Snap42_8']];nom=x[ids['Nom']];res=x[ids['Residual']]
        log('decomposition discrepancy',abs(v-nom-res).max())
        for j in np.flatnonzero((v.max(1)>0)&(x[ids['Deep1']].max(1)==0)&(x[ids['Deep2']].max(1)==0)):
            old=fair_check.integrate(a[j],32)[2]
            row=a[j].copy();e=row[48:64].reshape(4,4)[:row[64:65].view('u4')[0],:3]
            for i in range(1,len(e)):
                for k in range(i):
                    n=e[i]/np.linalg.norm(e[i]);u=e[k]/np.linalg.norm(e[k]);sign=1 if n@u>=0 else -1
                    if np.linalg.norm(n-sign*u)<=8e-6:e[i]=sign*e[k];break
            new=fair_check.integrate(row,32)[2]
            bins[old>0,new>0,nom[j].max()>0,np.any(res[j]!=0)]+=1
        log('disputed before, after, nominal positive, any correction',bins)
        return
    stat=x[ids['Status']]/scale
    if args.family not in ('window','gloss'):log('fallback, merged' if args.family=='snap' else 'fallback, ambiguous',np.sum(stat[:,0]>.5),np.sum(stat[:,1]>.5))
    if 'Away1' in ids:
        away=(x[ids['Away1']]+x[ids['Away2']])/scale
        log('disagreement in/out, outside sum response norm, outside affected',away.sum(0),int((away[:,1]>0).sum()))
    if args.bvh:independent(d,n,a,x,ids)
    if args.check:
        import fair_check
        fair_check.verify(a,scale,x,ids,args.family=='diffuse')
    if args.family=='snap':
        import fair_check
        fair_check.disputed(a,scale,x,ids)
    result=[]
    for family in ('Ref','Deep'):
        p=x[ids[family+'1']];r=x[ids[family+'2']];avg=(p+r)/2
        rms=lambda y:np.square(y).mean()**.5
        split=.5*(p-r)
        log('reference',family,'half rms,peak',rms(split),np.abs(split).max())
        pos=(p.max(1)>0)&(r.max(1)>0);dark=(p.max(1)==0)&(r.max(1)==0)
        dim=pos&((avg/scale).max(1)<.001)
        log('positive,dim,negative,ambiguous',pos.sum(),dim.sum(),dark.sum(),len(r)-pos.sum()-dark.sum())
        for i in q.order:
            t=lines[:,q.K:][lines[:,q.K:,1]==i,2]
            err=x[i]-avg
            row=dict(scene=args.scene,family=args.family,ref=family,mode=q.jobs[i][0],
                     ms=t.mean(),lo=t.min(),hi=t.max(),rms=rms(err),peak=np.abs(err).max(),
                     bias=err.mean(),down=np.minimum(err,0).mean(),up=np.maximum(err,0).mean(),
                     lost=int(((x[i].max(1)<=0)&pos).sum()),added=int(((x[i].max(1)>0)&dark).sum()),
                     negative=int((x[i].min(1)<0).sum()),dimrms=rms(err[dim]) if dim.any() else 0,
                     response=rms(err/scale),relative=rms(np.abs(err).sum(1)/np.maximum(avg.sum(1),.0001)),
                     rms1=rms(x[i]-p),peak1=np.abs(x[i]-p).max(),rms2=rms(x[i]-r),peak2=np.abs(x[i]-r).max(),
                     split=rms(split),splitPeak=np.abs(split).max(),count=n+m)
            result.append(row)
            if family=='Deep':log(row['mode'],*[format(row[k],'.5g') for k in ('ms','rms','peak','lost','added','negative','response','relative')])
    if args.table:
        if args.table.exists():
            with args.table.open() as f:result=[v for v in csv.DictReader(f) if (v['scene'],v['family'])!=(args.scene,args.family)]+result
        with args.table.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=result[0].keys(),lineterminator='\n');w.writeheader()
            for row in result:w.writerow({k:format(v,'.8g') if isinstance(v,float) else v for k,v in row.items()})

def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=['town','second','sponza'])
    p.add_argument('--packet',type=Path,help='local public Sponza source packet')
    p.add_argument('--family',choices=['direct','secondary','specular','diffuse','window','gloss','snap','issue'],default='direct')
    p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    p.add_argument('--table',type=Path)
    p.add_argument('--smoke',action='store_true')
    p.add_argument('--check',action='store_true')
    p.add_argument('--bvh',action='store_true',help='independent Blender CPU checks on direct only')
    a=p.parse_args()
    need(not a.bvh or (a.family in ('direct','snap') and not a.smoke),'BVH requires full direct')
    if (a.src/'collective.h').exists():
        import persistent,shutil
        frozen=d/'pre'
        frozen.mkdir()
        for name in run.files(a.src):shutil.copy2(a.src/name,frozen/name)
        persistent.prior_collective(frozen)
        a.src=frozen
    need(h.comparison.fingerprint(run.files(a.src))=='65921d670f1053098581b82d2612ad7d356cc501d1fc7934620c267b8bbad5f9','expected pre-collective snapshot')
    acquire(d,a)
if __name__=='__main__':sys.exit(scratch.managed(main))
