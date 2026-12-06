"""Frozen native dynamic comparison. See DOMAIN_PROTOCOL.md and DOMAIN_FRONTIER.md."""
import sys
sys.dont_write_bytecode=True
import csv,io,hashlib,domain_counts
import source_frontier as sf,finite,domain_scene,domain_reservoir
from finite import (np,run,need,log,Path,comparison,Image,ImageDraw,shutil,json,
                    os,re,subprocess,scratch,argparse)
here=Path(__file__).parent
protocol='941509dcd17a61edf6d2386330c53d031b68b55b509e9fdec777ea5cf92bc40d'
labels={'S':'Spiral','F':'Adaptive','I':'Fresh RIS','R':'Reservoir','U':'Raw target',
        'P':'Prior aperture','A':'Adaptive spiral','D':'Domain','T':'Tiled domain','C':'Tiled adaptive','O':'Overflow','B':'Unmerged','M':'Mapped samples'}
# Optional contour extension. The original runner, labels and thresholds
# remain available with their frozen defaults.
contour=dict(L=30,N=31,Z=32,W=33)
labels.update(L='Crossings',N='Silhouette',Z='Positive + N',W='Core',G='Positive pilot')
domain_ids=dict(B=20,D=21,M=22,T=23,O=24,C=23,**contour)
groups=('SAFIRU','P','DBMTOC')
default='S16 S64 S256 A16 A64 A256 F16 F64 F256 I16 I64 R4 R16 R64 U16 P16 P64 P256 D64 M64 O64 T16 T64 T256 C16 C64 C256'
metrics='spatial tile motion motionTile late lateTile lateMotion lateMotionTile crop cropMotion cropPeak warm warmMotion warmPeak'.split()
clock='mean fps p50 p95 p99 run1 run2 gpu update first metal rss compile'.split()
fields=['build','scene','mode','power','rays0','rays1','cropSite','warmSite','oldContact']+clock+[f'{r}_{m}' for r in ('model','cycles') for m in metrics]
def flags(k):
    f,n=k[0],int(k[1:])
    if f in domain_ids:
        return sf.options('P',n)+' --emitter-method '+str(domain_ids[f])
    return sf.options('Q' if f in 'IRU' else 'J' if f in 'AG' else f,n)
def binary(d,k):
    return d/(k[0] if k[0] in 'FAIRUCG' else 'engine')/'world'
def setup(d,name,modes):
    need(hashlib.sha256((here/'DOMAIN_PROTOCOL.md').read_bytes()).hexdigest()==protocol,'changed protocol')
    if name=='town':
        finite.prepare(d)
        track=tuple(range(8))+tuple(range(25,33))
        xy=(960,1200)
    else:
        domain_scene.prepare(d)
        track=tuple(range(8))
        xy=domain_scene.crop[::-1]
    frames=run.load(d/'sphere/frames.json')
    need(all(len(f['lights'])==2 and min(l['radius'] for l in f['lights'])>0 for f in frames),'two positive-radius lights')
    (d/'track.json').write_text(json.dumps([frames[i] for i in track]))
    run.build(d/'engine')
    for k in modes:run.MODES[k]=flags(k)
    variants(d,modes)
    log('frozen',name,comparison.fingerprint(run.files(d/'engine')),track,xy)
    return track,xy

def variants(d,modes):
    for key in sorted({k[0] for k in modes}&set('FAIRUCG')):
        shutil.copytree(d/'engine',d/key)
        if key in 'FACG':
            p=d/key/'source_controls.metal'
            s=p.read_text();mark='if(flat)count=min(4u,max(1u,count/16u));'
            need(s.count(mark)==1,'adaptive anchor')
            s=s.replace(mark,'if(flat)count=max(4u,(EMITTER_COUNT+7u)/8u);' if key in 'ACG' else 'if(flat)count=(count+7u)/8u;')
            if key in 'ACG':
                # Reuse the static angle table for the short/full sequence.
                # Four pilot directions determine count only. Ignore their mean.
                a=s.index('    float3 sum=0;')
                s=s[:a]+"""
    float3 sum=0;
    for(uint j=0;j<count;j++){
        float q=(float(j)+.5f)/float(count);
        float3 t=emitterRule[j];
        sum+=sourceDisk(scene,a,q,sqrt(q)*(t.y*a.X+t.z*a.Y));
    }
    return sum/float(count);
}
"""
            if key=='G':
                mark='bool flat=all(hi-lo<=.08f*hi);'
                need(s.count(mark)==1,'positive pilot anchor')
                s=s.replace(mark,'bool flat=any(lo>0)&&all(hi-lo<=.08f*hi);')
            if key=='C':
                # Keep the A pilot locations and quotas on unresolved support.
                s=s.replace('#if SOURCE_METHOD == 2 || SOURCE_METHOD == 3','#if 1')
                domain=d/key/'domain.metal'
                q=domain.read_text()
                mark='    bool smooth=!a.inside'
                need(q.count(mark)==1,'domain fallback anchor')
                domain.write_text(q.replace(mark, '    if(!shape)return conventionalSource(scene,g,false,a,sourceHash(sourceHash(light)+37u));\n'+mark))
            p.write_text(s)
        else:domain_reservoir.install(d/key,key!='I',key!='U')
        log('variant',key,comparison.fingerprint(run.files(d/key)))

def history(d,k,track):
    args=[binary(d,k),*flags(k).split(),'--scene',d/'sphere/scene.json','--out',d/('audit'+k),
          '--frames',d/'track.json','--count',str(len(track))]
    out=subprocess.check_output(args,text=True,env=dict(os.environ,ASPECT_HISTORY_CHECK='1'))
    a=np.array(re.findall(r'^history (\d+) (\d+) (\d+) (\d+) (\d+)$',out,re.M),dtype=np.int64)
    need(len(a)==len(track) and not a[0,3:].any() and a[:,3:].sum(0).min()>0,'history inactive')
    need(not a[a[:,0]==a[:,1],3:].any(),'stale reuse')
    log('history',k,'reset',[track[i-1] for i,j,*_ in a if i==j], 'eligible, temporal, spatial',a[:,2:].sum(0))

def timing(d,modes,track):
    rows={k:[] for k in modes}
    for i,order in enumerate((modes,modes[::-1])):
        for k in order:
            for retry in range(3):
                out=d/f'time{i}-{k}-{retry}'
                counters={}
                q=run.invoke(binary(d,k),d/'sphere',k,len(track),0,out,frames=d/'track.json',counters=counters)
                setup_ms=counters.get('domain_compile_us',0)/1000
                need((setup_ms>0)==(k[0] in domain_ids),'domain compile receipt')
                power='/'.join('AC' if 'AC Power' in x.splitlines()[0] else 'other' for x in q['power'])
                log('pass',i,k,power,*[round(q[m],3) for m in ('mean','gpu','launch_first')])
                if power=='AC/AC':break
            a=run.read(out/'frames.csv')
            dt=np.diff([float(a[0]['begin_us'])]+[float(z['done_us']) for z in a])/1000
            need(abs(dt.mean()-q['mean'])<1e-5,'time interval')
            rows[k].append((dt,np.array([q[x] for x in ('gpu','update','launch_first','metal','rss')]+[setup_ms]),power))
    result={}
    for k,((a,u,p),(b,v,q)) in rows.items():
        t=np.r_[a,b]
        values=[t.mean(),1000/t.mean(),*np.percentile(t,[50,95,99]),a.mean(),b.mean(),
                *((u+v)[:3]/2),*(np.maximum(u,v)[3:5]/1e6),.5*(u[5]+v[5])]
        result[k]=dict(zip(clock,np.round(values,6)),power='AC' if p==q=='AC/AC' else 'mixed')
        log('clock',k,result[k])
    return result

def capture(d,k,track,poses):
    out=d/('capture'+k)
    # Preserve generation-dependent random choices. Stateless captures
    # can jump directly to each tested pose.
    fs=d/'track.json';order=track
    if k[0] not in 'IRU':
        order=poses
        source=run.load(d/'sphere/frames.json')
        fs=d/'selected.json';fs.write_text(json.dumps([source[i] for i in order]))
    keep=[order.index(i) for i in poses]
    files=run.invoke(binary(d,k),d/'sphere',k,len(order),0,out,keep,frames=fs,paths_only=True)
    try:return {i:files[order.index(i)].read_bytes() for i in poses}
    finally:shutil.rmtree(out)

def score(pair,crop):
    if crop:return [*sf.pair(*pair),np.max(np.abs(pair))]
    return sf.score(*pair)

def images(d,modes,track,xy,plate,godot,plate_modes=None,hard_sites=None,extra_captures=None):
    x,y=xy; box=np.s_[y:y+240,x:x+240]
    pairs=[track[:2],track[-2:],track[:2],track[5:7]]
    poses=sorted(set(sum(pairs,())))
    stores={k:capture(d,k,track,poses) for k in modes}
    if extra_captures:
        extra_captures(d,track,poses,stores)
        modes=list(stores)
    log('captures',len(stores))
    if all(k in stores for k in ('I16','R16','U16')):
        base=sf.image(stores['I16'][0])
        for k in ('R16','U16'):
            log('reset RGB max difference vs fresh',k,np.abs(sf.image(stores[k][0])-base).max())
        log('warm changed >32 vs fresh',int((np.max(np.abs(sf.image(stores['R16'][6])-sf.image(stores['I16'][6])),axis=2)>32).sum()))
    sites={k:{} for k in modes}
    dense=sf.dense(d,poses)
    log('dense ready')
    result={k:{'model':[],'cycles':[]} for k in ['split',*modes]}
    for j,ids in enumerate(pairs):
        crop=j>=2
        finite.ids=ids
        ref=finite.cycles(d,xy if crop else None)
        def pair(read):
            return np.stack([read(i) for i in ids]).astype('f4')
        def load(paths):
            return pair(lambda i:sf.image(paths[i])[box if crop else ...])
        a,b,target=map(load,dense)
        physical=pair(lambda i:ref[i][0])
        if godot and j in (0,2):
            external=pair(lambda i:sf.image(godot/f'{i:06d}.png')[box if crop else ...])
            log('Godot point vs direct sphere',crop,score(external-physical,crop))
        noise=(pair(lambda i:ref[i][1])-pair(lambda i:ref[i][2]))*.5
        result['split']['model']+=score((a-b)*.5,crop)
        result['split']['cycles']+=score(noise,crop)
        for k in modes:
            z=load(stores[k])
            if k in ('V16','K16') and 'X16' in stores:
                old=load(stores['J16' if k=='K16' else 'X16'])
                for i,pose in enumerate(ids):
                    yy,xx,c=np.unravel_index(np.abs(z[i]-old[i]).argmax(),z[i].shape)
                    idx=i,yy,xx
                    log('later peak',k,pose,xx+(x if crop else 0),yy+(y if crop else 0),c,old[idx],z[idx],physical[idx],noise[idx])
            if j==1 and ids[0]==31:
                sites[k]['oldContact']='/'.join(map(str,z[0,1242,1668].astype(int)))
            if hard_sites:
                for key,(pose,px,py,local) in hard_sites.items():
                    if pose not in ids or local!=crop:continue
                    ix,iy=(px-x,py-y) if crop else (px,py)
                    loc=(ids.index(pose),iy,ix)
                    sites[k][key]=' '.join(map(str,np.r_[z[loc],physical[loc]].astype(int)))
            if crop:
                f,yy,xx,c=np.unravel_index(np.abs(z-physical).argmax(),z.shape)
                sites[k]['cropSite' if j==2 else 'warmSite']=f'{ids[f]} {x+xx} {y+yy} {c} {int(z[f,yy,xx,c])} {int(physical[f,yy,xx,c])}'
            result[k]['model']+=score(z-target,crop)
            result[k]['cycles']+=score(z-physical,crop)
        if plate and j==3:
            names=[k for k in (plate_modes or ['S64','F64','R16','P64','A64','T64','C64']) if k in stores]
            im=Image.new('RGB',(252*(len(names)+1),539),'#112132')
            pen=ImageDraw.Draw(im)
            for t,k in enumerate(names+['Cycles 512']):
                pen.text((10+t*252,9),k+'  '+labels[k[0]] if k in stores else k,font=sf.font(17))
                for i,v in enumerate(physical if k not in stores else load(stores[k])):
                    im.paste(Image.fromarray(v.astype('u1')),(10+t*252,38+i*251))
            im.save(plate,quality=94,subsampling=0)
        log('pair',ids,'crop',crop)
    return {k:{f'{r}_{m}':round(float(z),6) for r,v in a.items() for m,z in zip(metrics,v)}|sites.get(k,{}) for k,a in result.items()}

def tiers(ref):
    if ref=='model':
        for s in (4,2,1,.75,.5,.35,.25):
            yield s,[s,6*s,1.5*s,8*s]*2+[3*s,4*s,min(255,128*s)]*2
    else:
        for key,(a,b,c,e,f,g,h) in zip(('broad','working','close','strict'),
             ((15,20,65,85,22,28,255),(9,12,48,60,12,15,192),
              (7,10,40,50,8,10,128),(6.8,10,40,50,6,8,96))):
            yield key,[a,c,b,e]*2+[f,g,h]*2

def worst(row,ref,limit):
    return max(float(row[f'{ref}_{m}'])/v for m,v in zip(metrics,limit))

def compare(rows):
    for name in sorted(set(r['scene'] for r in rows)):
        active=[r for r in rows if r['scene']==name and r['power']=='AC' and r['model_spatial']]
        for ref in ('model','cycles'):
            for key,limit in tiers(ref):
                def group(g):
                    q=[r for r in active if r['mode'][0] in g and worst(r,ref,limit)<=1]
                    if not q:return '—'
                    a=min(q,key=lambda r:float(r['mean']))
                    return f"{a['mode']} {float(a['mean']):.2f} ({float(a['fps']):.2f})"
                log(name,ref,key,*[group(g) for g in groups])
                if key in (1,'working'):
                    for ms in (40,160,800):
                        log(name,ref,'budget',ms,[
                            min([(round(worst(r,ref,limit),4),r['mode']) for r in active
                                 if r['mode'][0] in g and float(r['mean'])<=ms],default=None) for g in groups])

def main(d,extra=None,split_results=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('actions',nargs='+',choices=['smoke','time','counts','images','review'])
    p.add_argument('--scene',choices=['town','second'],default='town')
    p.add_argument('--modes',default=default)
    p.add_argument('--table',type=Path)
    p.add_argument('--extend',action='store_true',help='add independent phases to same frozen timings')
    p.add_argument('--plate',type=Path)
    p.add_argument('--godot',type=Path)
    a=p.parse_args()
    if a.actions==['review']:
        return compare(list(csv.DictReader(a.table.open())))
    modes=a.modes.split()
    track,xy=setup(d,a.scene,modes)
    build=comparison.fingerprint(run.files(d/'engine'))
    result={}
    if a.extend:
        need(a.table,'extend a timing table')
        existing=list(csv.DictReader(a.table.open()))
        need(all(r['scene']==a.scene and r['build']==build for r in existing),'scene or engine drift')
        result={r['mode']:r for r in existing}
        if 'time' in a.actions:
            need(not any(result.get(k,{}).get('mean') for k in modes),'duplicate timed extension')
        else:
            need(set(modes)==set(result)-{'split'},'mode drift')
    if 'smoke' in a.actions:
        for k in modes:
            if k[0] in 'RU':history(d,k,track)
            else:
                out=run.invoke(binary(d,k),d/'sphere',k,1,0,d/('smoke'+k),[0])[0]
                need(out.max()>out.min(),'empty')
                log('smoke',k,out.mean())
    def save():
        if a.table:
            with a.table.open('w',newline='') as f:
                w=csv.DictWriter(f,fieldnames=fields)
                w.writeheader()
                for k,row in result.items():w.writerow(dict(row,build=build,scene=a.scene,mode=k))
    if 'time' in a.actions:
        for k,r in timing(d,modes,track).items():result.setdefault(k,{}).update(r)
        save()
    if 'counts' in a.actions:
        for k in modes:
            if a.extend and all(result.get(k,{}).get(q) for q in ('rays0','rays1')):continue
            result.setdefault(k,{}).update(domain_counts.count(d,binary,k,flags))
            save()
    if 'images' in a.actions:
        for k in modes:
            if k[0] in 'RU':history(d,k,track)
        scores=images(d,modes,track,xy,a.plate,a.godot,**((extra or {}).get(a.scene,{})))
        if split_results:split_results(scores,a.scene)
        for k,r in scores.items():result.setdefault(k,{}).update(r)
    save()
if __name__=='__main__':sys.exit(scratch.managed(main))
