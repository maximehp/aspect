"""Counter builds and paired physical checks on the private renderer."""
import cycles_adopt as c
from cycles_adopt import np,need,x
from cycles_moment_checks import score,untimed
import hashlib
def image(d,k,n):
    r,z,_=c.render(d,k,n,2,True,True)
    r.update(mapProbe=r['map'],exportProbe=r['export'])
    for column in untimed:r.pop(column,None)
    z=z[:,0]
    r.update(negative=np.any(z<0,axis=-1).sum(),linearPair=hashlib.sha256(z).hexdigest())
    return r,z
import hostexec_patch as patch

def audit(d,a,rows,save):
    for k in a.kinds:
        for level in a.levels:
            need(level!='adaptive','counts change adaptive stopping')
            r,z=image(d,k,level)
            z*=int(level)
            print('range',z.min(),z.max(),float(np.max(abs(z-np.rint(z)))),flush=True)
            limit=5000 if k.startswith('audit_') else 64 if k in patch.traffic else 12 if k.startswith('count') else 2 if k in ('materials','closurecheck') else 1
            need(z.min()>=0 and z.max()<=limit*int(level) and np.allclose(z,np.rint(z),atol=.002,rtol=0),'counter film')
            extra={}
            if k.startswith('audit_'):
                high=np.floor(z/64)
                groups,whole,any_lane=np.remainder(high,64).sum((0,1,2),dtype='f8').astype('i8')
                attempts,proposed,zero=np.floor(high/64).sum((0,1,2),dtype='f8').astype('i8')
                need(groups>=any_lane>=whole and attempts>=proposed and zero==0,'SIMD counters')
                extra=dict(groups=groups,whole=whole,partialGroups=any_lane-whole,earlyCalls=attempts,earlyBlock=proposed)
                z%=64
                del high
            n,b,u=np.rint(z).sum((0,1,2),dtype='f8').astype('i8')
            if k=='countdirect':
                names='compiled textured flat'.split()
                need(n>=b>=u and n>0,'UV count')
            elif k in patch.traffic:
                names='stockReads heldReads issueGroups'.split()
                need(n+b>=u>0 and n+b<=32*u,'logical load issue')
            elif k.startswith('count'):
                names=('calls served schlick' if k in ('countcurve','countkey') else 'calls served laws').split()
                need(n>=b>=u and u>0,'empty angular sharing')
            elif k=='closurecheck':
                names='arrivals different aboveMicro'.split()
                need(n>=b>=u and n>0,'closure comparison')
            elif k=='materials':
                names='arrivals compiled textured'.split()
                need(n>=b>=u and b>0,'empty material activation')
            elif k in patch.proofs:
                names='annulus proposed wrong'.split()
                need(n<=b and b>0,'empty support test')
            else:
                names='queued reused wrong'.split()
                need(n==r['shadowThreads'] and n>=b>=u and b>0,'empty contact check')
            result=rows[f'audit-{k}-{level}']=dict(zip(names,[n,b,u]),specialized=r['specialized'],**extra)
            if result.get('wrong',0):result['firstDispute']=' '.join(map(str,np.argwhere(z[...,2]>0)[0]))
            print(k,level,result,flush=True);save()
            del z

def difference(r,z,v,prefix):
    change=z-v
    peak=np.unravel_index(abs(change).argmax(),change.shape)
    codes=x.ref.display(z).astype('i2')-x.ref.display(v)
    r.update({prefix+'Site':' '.join(map(str,peak)),prefix+'Peak':abs(change[peak]),
              prefix+'Sample':z[peak],prefix+'Other':v[peak],
              prefix+'RMS':c.rms(change),prefix+'Over':np.sum(abs(change)>.001),
              prefix+'Display':c.rms(codes),prefix+'DisplayPeak':abs(codes).max(),
              prefix+'Over8':np.count_nonzero(abs(codes).max(-1)>8)})
def compare(d,a,rows,save):
    local=c.render(d,'stock',64,2,True,seeds=(7081,7082),clip=x.box[a.scene])[1]
    full=c.render(d,'stock',16,2,True,seeds=(7081,7082))[1]
    def split(z):return (x.ref.display(z[:,0]).astype('f4')-x.ref.display(z[:,1]))*.5
    r=rows['split']={}
    c.h.metrics(r,split(full),split(local))
    for label,z in [('full',full),('local',local)]:
        delta=(z[:,0]-z[:,1])*.5
        r[label+'Linear']=c.rms(delta);r[label+'LinearMotion']=c.rms(delta[1]-delta[0])
    save()
    expected=full.mean(1),local.mean(1)
    display=tuple(map(x.ref.display,expected))
    splitCrop=split(local)
    del full,local
    worst=None
    if a.scene=='second' and 'direct' in a.kinds and '8' in a.levels:
        # Original one-path smoke crossed a linear gate here.
        inspect_patch(d,rows,'local-smoke',select('direct-1',(0,648,2355,0),*[image(d,m,'1')[1] for m in ('stock','forward','direct')]))
        save()
    for level in a.levels:
        crops={};held={}
        compare_to=dict(late='carrier',cast='carrier',lane='cast',radial='cast',packed='constant',
                        combined='packed',small='combined',latehit='harvest',early='harvest',tile='early',
                        fused='paired',direct='fused',cell='cellbase',subset='cellbase',prepare='idle',curve='prepare',keycurve='keyidle')
        for k in ['stock','forward']+[v for v in a.kinds if v not in ('stock','forward')]:
            if (f'{k}-{level}' not in rows and k not in ('stock','forward') and
                not (level=='8' and k in patch.keys and 'refresh-'+k in rows)):continue
            r,z=image(d,k,level)
            if k=='stock':base=(z,x.ref.display(z))
            if k=='forward':prior=z
            crops[k]=score(r,z,base,display,expected,a.scene,splitCrop)
            difference(r,z,prior if k not in ('stock','forward') else base[0],'prior')
            if k in compare_to.values():held[k]=z
            if compare_to.get(k) in held:
                diff=z-held[compare_to[k]]
                r.update(control=compare_to[k],controlRMS=c.rms(diff),controlPeak=abs(diff).max())
                del diff
            if k not in ('stock','forward'):
                rank=(float(r['priorDisplayPeak']),float(r['priorPeak']))
                if rank[1] and (worst is None or rank>worst[0]):
                    delta=x.ref.display(z).astype('i2')-x.ref.display(prior)
                    site=np.unravel_index(abs(delta).argmax(),delta.shape) if rank[0] else tuple(map(int,r['priorSite'].split()))
                    worst=rank,select(f'{k}-{level}',site,base[0],prior,z)
                    del delta
            print(k,level,r['shadowThreads'],r['spatial'],r['motion'],r['tier'],r['priorPeak'],r['priorDisplayPeak'],flush=True)
            rows[f'image-{k}-{level}']=r;save()
            del z
        # Repeat ordinary and prior on the same states without relying
        # on deterministic shadow queue order.
        for k,other in [('stock',base[0]),('forward',prior)]:
            r,z=image(d,k,level)
            difference(r,z,other,'within')
            rows[f'repeat-{k}-{level}']=r;save()
            del z
        if a.plate and level=='8' and len(crops)>=3:
            name='fused' if 'fused' in crops else min((k for k in crops if k not in ('stock','forward')),key=lambda k:float(rows[k+'-8']['ms']))
            plate(a.plate,a.scene,[('Cycles 8',crops['stock']),('Forward 8',crops['forward']),
                                     (name.title()+' 8',crops[name]),('CPU 64 + 64',display[1])])

    if worst:inspect_patch(d,rows,'local-visible',worst[1]);save()

def smoke(d,a,rows,save):
    baseline=None
    for k in a.kinds:
        r,z,_=c.render(d,k,'1',1,True,True)
        print(k,r['surfaceThreads'],r['shadowThreads'],r['closestThreads'],r['forwardThreads'],
              z.min(),z.max(),z.mean(axis=(0,1,2,3)),flush=True)
        if k in patch.proofs or k.startswith('audit_'):continue
        if baseline is None:baseline=z
        else:
            e={};difference(e,z,baseline,'first')
            print(e,flush=True)

def inspect_patch(d,rows,name,patch):
    # Follow a flagged extreme at native coordinates with an independently
    # seeded 12-square CPU reference. Keep the originally acquired candidate.
    key,u,v,i,images=patch
    z=physical_patch(d,u,v)
    mean=z.mean(1)
    ref=x.ref.display(mean)
    split=.5*(x.ref.display(z[:,0]).astype('f4')-x.ref.display(z[:,1]))
    r=rows[name]=dict(trigger=key,xy=f'{u} {v}',site=' '.join(map(str,i)),target=mean[i],
        split=c.rms(split),splitMotion=c.rms(split[1]-split[0]),siteHalf=.5*abs(z[:,0][i]-z[:,1][i]))
    for tag,t in zip(('stock','forward','candidate'),images):
        e=x.ref.display(t).astype('i2')-ref
        r[tag+'CodeRMS']=c.rms(e)
        r[tag+'Motion']=c.rms(e[1]-e[0])
        r[tag+'Linear']=c.rms(t-mean)
        r[tag+'At']=t[i]
    print(name,r,flush=True)

def select(key,i,*images):
    f,y,x0,j=map(int,i)
    u,v=min(3825,max(3,x0-6)),min(2145,max(3,y-6))
    return key,u,v,(f,min(11,max(0,y-v)),min(11,max(0,x0-u)),j),[z[:,v:v+12,u:u+12].copy() for z in images]

def plate(path,scene,pairs):
    """One native animated panel per room. Decode both poses losslessly."""
    from PIL import Image,ImageDraw
    path.mkdir(parents=True,exist_ok=True)
    frames=[]
    for i in range(2):
        out=Image.new('RGB',(240*len(pairs),272),'#172333')
        draw=ImageDraw.Draw(out)
        for j,(label,z) in enumerate(pairs):
            draw.text((j*240+8,9),f'{label}   /   pose {i}',fill='white')
            out.paste(Image.fromarray(z[i]),(j*240,32))
        frames.append(out)
    dest=path/f'host-{scene}.webp'
    frames[0].save(dest,save_all=True,append_images=frames[1:],duration=900,loop=0,lossless=True,method=6)
    with Image.open(dest) as check:
        need(check.n_frames==2,'missing motion frame')
        for i,v in enumerate(frames):
            check.seek(i)
            need(np.array_equal(check.convert('RGB'),v),'comparison changed')

def stabilize(d,a,rows,save):
    pairs={k:[] for k in a.kinds}
    for order in (a.kinds,a.kinds[::-1]):
        for k in order:
            pilot,_,_=c.render(d,k,'8',1)
            paid,_,w=c.render(d,k,'8')
            q=pairs[k];q.append((pilot,paid,w))
            v=np.concatenate([p[2] for p in q])
            r=rows['refresh-'+k]=dict(poses=len(v),ms=v.mean(),fps=1000/v.mean(),
                                     p95=np.percentile(v,95),afterFirst=v.reshape(-1,4)[:,1:].mean(),
                                     power=' '.join(p[1]['power'] for p in q))
            for field in ('first','process','rssMB'):
                r[field]=np.mean([p[1][field] for p in q])
            r['pilotProcess']=np.mean([p[0]['process'] for p in q])
            r['chargedProcessPerFrame']=(r['pilotProcess']+r['process']+float(rows['source-'+k]['copyPatch']))/4
            r['chargedProcessFPS']=1000/r['chargedProcessPerFrame']
            for i,p in enumerate(q):
                r[f'pass{i+1}']=p[2].mean()
                r[f'pilotProcess{i+1}']=p[0]['process']
            print('immediate',k,r,flush=True);save()

def primed(d,a,rows,save):
    pairs={}
    for order,levels in ((a.kinds,['1','adaptive','32']),(a.kinds[::-1],['1'])):
        for k in order:
            pilot,_,_=c.render(d,k,'1',1)
            for level in levels:
                if level not in a.levels:continue
                paid,_,w=c.render(d,k,level)
                key=f'{k}-{level}'
                q=pairs.setdefault(key,[])
                q.append((pilot,paid,w))
                v=np.concatenate([p[2] for p in q])
                r=rows[key]=dict(paid)
                r.update(poses=len(v),ms=v.mean(),fps=1000/v.mean(),p50=np.percentile(v,50),
                    p95=np.percentile(v,95),afterFirst=v.reshape(-1,4)[:,1:].mean(),
                    power=' '.join(p[1]['power'] for p in q))
                for field in ('first','update','launchFirst','process','excludingSync','explicitSync','sceneBVH','objectBVH'):
                    if field in paid:r[field]=np.mean([p[1][field] for p in q])
                for field in ('rssMB','cyclesMB'):r[field]=max(p[1][field] for p in q)
                r['pilotProcess']=np.mean([p[0]['process'] for p in q])
                for j,p in enumerate(q):r[f'run{j+1}']=p[2].mean()
                for life in (64,3600):
                    ms=(r['process']+float(rows['source-'+k]['copyPatch'])+(life-4)*r['afterFirst'])/life
                    r[f'life{life}ms']=ms;r[f'life{life}fps']=1000/ms
                    ms+=r['pilotProcess']/life
                    r[f'plusPilot{life}ms']=ms;r[f'plusPilot{life}fps']=1000/ms
                print(key,r['ms'],r['fps'],r['afterFirst'],flush=True);save()

def resume(d,a,rows,save):
    """Resume only when each interrupted first order has an identifiable maximum.
    The original four values are recoverable up to after-first permutation.
    All reported statistics are invariant to that permutation.
    """
    need(a.levels==['8'],'only fixed eight')
    original=c.render
    saved={}
    for k in a.kinds:
        r=rows[k+'-8'].copy()
        need(int(r['poses'])==4 and not r.get('run2'),'not an interrupted pair')
        for key,v in list(r.items()):
            if not v:del r[key];continue
            try:r[key]=float(v)
            except ValueError:pass
        hi=r['first']
        need(hi>r['p95'],'first is not uniquely identified maximum')
        c2=(r['p95']-.85*hi)/.15
        c1=2*r['p50']-c2
        lo=4*r['ms']-hi-c1-c2
        need(0<lo<=c1<=c2<=hi,'inconsistent quantiles')
        w=np.array([hi,lo,c1,c2])
        need(np.allclose([w.mean(),*np.percentile(w,[50,95]),w[1:].mean()],
                         [r['ms'],r['p50'],r['p95'],r['afterFirst']],rtol=1e-10),'aggregate replay')
        saved[k]=r,None,w
    def one(d,k,level):
        return saved.pop(k) if k in saved else original(d,k,level)
    c.render=one
    try:c.timing(d,a,rows,save)
    finally:c.render=original


def physical_patch(d,u,v):
    original=c.adapter
    def small(base,adaptive=False):
        s=original(base,adaptive)
        for a,b in [('x+242.25','x+14.25'),('y+241.75','y+13.75'),('(244,244)','(16,16)'),
                    ('v:v+240,u:u+240','v:v+12,u:u+12'),('(240,240,3)','(12,12,3)')]:
            s=c.replace(s,a,b)
        return s
    c.adapter=small
    try:z=c.render(d,'stock',4096,2,True,seeds=(51047,51053),clip=(u,v))[1]
    finally:c.adapter=original
    return z

def peak(d,a,rows,save):
    """Post hoc check of the most divergent retained Kitchen Fused scalar."""
    need(a.scene=='second' and a.kinds==['stock'],'supplement uses untouched Kitchen CPU')
    q=rows['image-fused-1']
    f,y,x,j=map(int,q['priorSite'].split())
    u,v=min(3825,max(3,x-6)),min(2145,max(3,y-6))
    pair=physical_patch(d,u,v)[f,:,y-v,x-u,j]
    rows['local-fused-scalar']=dict(site=q['priorSite'],target=pair.mean(),
        siteHalf=.5*abs(pair[0]-pair[1]),candidateAt=q['priorSample'],forwardAt=q['priorOther'])
    print(rows['local-fused-scalar']);save()
