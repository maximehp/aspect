"""Native collective finite lighting. Every generated frame lives in managed scratch."""
import sys
sys.dont_write_bytecode=True
import argparse,csv,re,shutil,subprocess
from pathlib import Path
import moment as M,domain_frontier as f,persistent,domain_law
from finite import np,log,need,scratch,run,comparison
here=Path(__file__).parent
default='S16 N16 L16 F16 D16 S64 N64 L64 I64 J64 P64 F64 H64 G64 A64 V64 B64 C64 D64 T64 U64 X64 Y64 Z64'
labels=dict(S='Hardware',N='36',L='46',I='Inline',J='Serial',P='Split',F='Fused',H='Oriented fan',G='Fan + clear',A='4096 hardware',V='4096 signs',K='Packed',W='Warp32',R='Bounded joint',
            B='Bounded clear',C='Clear',D='Joint',T='8 rings',U='256 rings',
            X='Expanded',Y='Expanded arcs',Z='Expanded joint')
def options(k):
    c,n=k[0],int(k[1:])
    v=domain_law.options(-1 if c=='S' else 46 if c=='L' else 36,n)+' --no-reflect --no-glass'
    mode={'I':4,'J':1,'P':2,'F':3,'H':3,'G':3,'A':3,'V':3,'K':3,'W':3,'R':3,'D':3,'T':3,'U':3,'Y':3,'Z':3}.get(c,0)
    if mode:v+=f' --collective {mode} --collective-rings '+str({'T':8,'U':256}.get(c,64))
    if c in 'BCDGZR':v+=' --clear-integral '+('1' if c in 'BR' else '2')
    return v
def exe(d,k):return d/('wider' if k[0] in 'XYZ' else 'H' if k[0]=='G' else k[0] if k[0] in 'HAVKW' else 'engine')/'world'
def setup(d,a,modes):
    original=f.sf.options
    f.sf.options=lambda *args,**kwargs:original(*args,**kwargs)+' --no-reflect --no-glass'
    # Reuse the public packet, changing only emitter integration.
    f.binary=exe
    f.labels.update(labels)
    f.domain_ids={k:36 for k in labels if k!='S'}
    track,xy=f.setup(d,a.scene,[])
    if getattr(a,'prior_policy',False):
        persistent.prior_policy(d/'engine')
        persistent.host(d/'engine/world')
    if any(k[0] in 'XYZ' for k in modes):
        import reach_compile
        target=d/'wider'
        shutil.copytree(d/'engine',target)
        reach_compile.patch(target,a.expansion)
        persistent.host(target/'world')
    if any(k[0] in 'HAVKWG' for k in modes):
        import collective_fan
        collective_fan.install(d,modes)
    for k in modes:run.MODES[k]=options(k)
    return track,xy

def invoke(d,k,tag,n,extra='',path=None,frames=None):
    flags=options(k)+' '+extra
    p=path or exe(d,k)
    cmd=[p,'--scene',d/'sphere/scene.json','--frames',frames or d/'track.json','--count',str(n),'--out',d/tag,*flags.split()]
    raw=subprocess.check_output(cmd,text=True)
    need('reflection=0' in raw and 'glass=0' in raw and 'indirect=disabled' in raw,'wrong optical path')
    return raw
def timing(d,modes,track):
    receipts={}
    startup={}
    active=None
    before=run.invoke
    def named(exe,scene,k,*args,**kwargs):
        nonlocal active
        active=k
        result=before(exe,scene,k,*args,**kwargs)
        frames=run.read(args[2]/'frames.csv')
        startup.setdefault(k,[]).append(float(frames[0]['begin_us'])/1000)
        return result
    old=run.verify_profile
    def verify(flags,out,packet):
        old(flags,out,packet)
        need('reflection=0 gather=0 normals=1 glass=0' in out,'wrong source profile')
        if '--collective' not in flags or flags[flags.index('--collective')+1]=='4':return
        counts=np.array(re.findall(r'arc_attempted=(\d+) arc_queued=(\d+)',out),int)
        limit=int(flags[flags.index('--collective-limit')+1]) if '--collective-limit' in flags else 65536
        need(counts.shape==(len(track),2) and np.array_equal(np.minimum(counts[:,0],limit),counts[:,1]),'count conservation')
        key=active
        row=dict(attempts=counts[:,0].sum(),admitted=counts[:,1].sum(),peakJobs=counts[:,0].max())
        if key in receipts and receipts[key]!=row:
            log('admission drift',key,receipts[key],row)
            row['deltaJobs']=row['attempts']-receipts[key]['attempts']
        receipts[key]=row
    run.verify_profile=verify
    run.invoke=named
    try:rows=f.timing(d,modes,track)
    finally:run.verify_profile=old;run.invoke=before
    for k,r in rows.items():r.update(receipts.get(k,{}),startup=round(float(np.mean(startup[k][-2:])),6))
    return rows

def metric(a,b):
    x=np.abs(a.astype('i2')-b)
    return int((x.max(2)>0).sum()),int(x.max()),float(np.mean(x.astype('f8')**2)**.5)
def check(d,track):
    # Include closure, zero-work dispatch and return to nonempty states.
    data=run.load(d/'track.json')
    seq=[data[0],dict(data[0],lights=[dict(l,radius=0) for l in data[0]['lights']]),data[6],data[0]]
    fs=d/'check.json';run.put(fs,seq)
    def images(k,opts,tag):
        run.MODES[tag]=opts
        return run.invoke(exe(d,k),d/'sphere',tag,len(seq),0,d/tag,range(len(seq)),frames=fs)
    issues=[]
    ref=images('I16',options('I16'),'inline')
    ordinary=images('N16',options('N16'),'ordinary')
    for c in ['J16','P16','F16']:
        candidate=images(c,options(c),c+'check')
        log('inline vs',c,[metric(ref[i],candidate[i]) for i in range(len(seq))])
        if max(metric(ref[i],candidate[i])[1] for i in ref)>1:issues.append(c+' non-roundoff delivery change')
        need(metric(ref[1],candidate[1])[1]==0,'zero-job frame')
        need(metric(candidate[0],candidate[3])[1]==0,'repeat after zero')
        if c=='J16':serial=candidate
        if c=='P16':split=candidate
    log('serial vs split', [metric(serial[i],split[i]) for i in range(len(seq))])
    log('split vs fused', [metric(split[i],candidate[i]) for i in range(len(seq))])
    # Overflow keeps the normal route per light. At most one final pixel
    # can differ from the unqueued, same-optics control by design.
    ov=' --collective-limit 1'
    limited=images('F16',options('F16')+ov,'limited')
    log('ordinary vs limited',[metric(ordinary[i],limited[i]) for i in range(len(seq))])
    if max(metric(ordinary[i],limited[i])[0] for i in ordinary)>1:issues.append('changes outside one admitted pixel')
    raw=invoke(d,'F16','capacity',len(seq),ov,frames=fs)
    count=[tuple(map(int,p)) for p in re.findall(r'arc_attempted=(\d+) arc_queued=(\d+)',raw)]
    log('attempts/capped',count)
    need(count[0][0]>1 and count[1]==(0,0) and all(b==min(a,1) for a,b in count),'overflow')
    # Exercise secondary shading. The collective dispatch is primary only.
    for c in ['I4','F4']:
        opts=options(c).split(' --no-reflect')[0].replace('--bypass','--surface-bounce 4 --donor-sky')
        opts+=' --collective '+('4' if c=='I4' else '3')
        run.MODES[c]=opts
        q=run.invoke(exe(d,c),d/'sphere',c,2,0,d/c,[0,1],frames=d/'track.json')
        if c=='I4':old=q
        else:
            differences=[metric(q[i],old[i]) for i in q]
            log('secondary inline vs fused',differences)
            if max(x[1] for x in differences)>1:issues.append('secondary differences')
    need(not issues,'review '+', '.join(issues))

def stages(d,modes,n=8,extra=''):
    # Extra GPU completions include synchronization and scheduling.
    # Drop selected work in scratch to expose marginal costs. Neither
    # partial frame is an image candidate. Compare complete paths separately.
    rows={}
    for k in modes:
        paths=[('full',exe(d,k))]
        if k[0] in 'PY':
            import collective_append
            app=d/(k+'append')
            shutil.copytree(exe(d,k).parent,app)
            collective_append.install(app)
            paths.append(('append',app/'world'))
            for label in ['noappend','nofallback']:
                folder=d/(k+label)
                shutil.copytree(exe(d,k).parent,folder)
                mark='        if(enqueueArc(g,a,m,light))return 0;'
                M.edit(folder,'domain.metal',mark,'        return 0;')
                if label=='nofallback':
                    # Keep classification and true early moments visible.
                    # Different sentinel colours force support evaluation.
                    mark='#if SOURCE_METHOD==32\n    if(!shape'
                    M.edit(folder,'domain.metal',mark,'    return float3(float(shape+m.size)*.0001f);\n'+mark)
                paths.append((label,folder/'world'))
        for mode,e in paths:
            tag='diag'+mode+k
            out=invoke(d,k,tag,n,'--stages '+(extra if '--collective ' in options(k) else ''),e)
            data=run.read(d/tag/'frames.csv')
            avg=lambda field:round(float(np.mean([float(t[field]) for t in data[1:]])),6)
            base=dict(pre=avg('map_gpu_ms')+avg('return_gpu_ms'))
            if '--collective ' not in options(k):
                owner=np.array(re.findall(r'coverage_gpu_ms=([\d.]+)',out),float)
                need(len(owner)==n,'combined owner and discovery')
                rows[k+'-'+mode]=dict(**base,ownerDiscovery=round(owner[1:].mean(),6),shade=avg('gpu_ms'))
                continue
            ms=np.array([s.split()[1:] for s in out.splitlines() if s.startswith('arc_ms ')],float)
            jobs=np.array(re.findall(r'arc_attempted=(\d+) arc_queued=(\d+)',out),int)
            need(ms.shape==(n,6) and len(jobs)==n,'stage records')
            row=dict(zip(('coverage','discovery','shade','size','evaluate','finish'),ms[1:].mean(0).round(6)))
            row.update(base)
            row.update(attempts=jobs[:,0].sum(),admitted=jobs[:,1].sum(),peak=jobs[:,0].max())
            if mode=='append':
                q=np.array([s.split()[1:] for s in out.splitlines() if s.startswith('append_ms ')],float)
                need(q.shape==(n,2),'append measurements')
                row.update(zip(('copy','reserve'),q[1:].mean(0).round(6)))
            rows[k+'-'+mode]=row
            log('stages',k,mode,row)
    return rows

def images(d,a,modes,track,xy,rows,peaks='FHCDZ'):
    sites=(dict(contact=(31,1668,1242,False),edge=(0,1194,1357,True),opening=(31,3354,1983,False),
                pooled=(32,2193,1668,False)) if a.scene=='town' else
           dict(contact=(5,680,549,True),edge=(1,638,531,True),opening=(0,2415,1440,False),
                change=(6,2357,1012,False),neighbor=(6,2360,1014,False),event=(0,2428,1536,False),
                transfer=(0,1910,1117,False),pooled=(7,605,9,False),local=(7,811,547,False)))
    strongest={}
    def inspect(d,track,poses,stores):
        # 46 uses history. Replay omitted states before scoring.
        for k in modes:
            if k[0]=='L':
                keep=[track.index(i) for i in poses]
                paths=run.invoke(exe(d,k),d/'sphere',k,len(track),0,d/('state'+k),keep,frames=d/'track.json',paths_only=True)
                stores[k]={i:paths[track.index(i)].read_bytes() for i in poses}
        for k in modes:
            n='N'+k[1:]
            if n not in stores:continue
            changed=large=peak=-1
            changed=large=0
            for pose in poses:
                v=f.sf.image(stores[k][pose]);b=f.sf.image(stores[n][pose])
                t=abs(v-b).max(2)
                changed+=int((t>0).sum());large+=int((t>32).sum())
                if t.max()>peak:
                    y,x=np.unravel_index(t.argmax(),t.shape);peak=int(t[y,x])
                    site=(pose,int(x),int(y));rgb=' '.join(map(str,np.r_[b[y,x],v[y,x]].astype(int)))
            rows[k].update(changed=changed,changed32=large,peak=peak,site=' '.join(map(str,site)),rgb=rgb)
            log('delta',k,changed,large,peak,site,rgb)
            if k[0] in peaks and k.endswith('64') and peak>0:strongest[k]=site
        for k in ('F64','H64','V64','T64','U64','N64'):
            if peaks!='FHCDZ' or k not in stores or 'A64' not in stores:continue
            changed=large=peak=0
            total=0.
            for pose in poses:
                diff=f.sf.image(stores[k][pose])-f.sf.image(stores['A64'][pose])
                total+=np.mean(diff*diff,dtype='f8')
                t=np.abs(diff).max(2)
                changed+=int((t>0).sum());large+=int((t>32).sum());peak=max(peak,int(t.max()))
            rows[k].update(vsA=round((total/len(poses))**.5,7),peakA=peak,changedA=changed,largeA=large)
        if a.plate:compare(d,a,stores,strongest,rows)
        if a.table:M.table(a.table,rows)
    scores=f.images(d,modes,track,xy,None,None,hard_sites=sites,extra_captures=inspect)
    for k,row in scores.items():
        rows.setdefault(k,{}).update(row)
        log('score',k,*[','.join(str(t) for t,v in f.tiers(ref) if f.worst(row,ref,v)<=1) or 'none' for ref in ('cycles','model')])

def compare(d,a,stores,sites,rows):
    from PIL import Image,ImageDraw
    # Re-render only the selected native crops using CPU Cycles.
    ref=f.finite.common.ref;old=ref.adapter()
    need('if not a.cpu:' in old,'CPU selector')
    ref.adapter=lambda:old.replace('if not a.cpu:',"c.device='CPU'\nif False:")
    im=Image.new('RGB',(1008,90+206*len(sites)),'#101827')
    pen=ImageDraw.Draw(im)
    def label(x,y,t,size=17):pen.text((x,y),t,font=f.sf.font(size),fill='#e4effd')
    label(14,12,'Native 4K   /   '+('Truck Town' if a.scene=='town' else 'Country Kitchen')+'   /   largest change from method 36 per route',22)
    label(278,56,'Previous 36');label(518,56,'Candidate');label(758,56,'Cycles CPU, 512 paths')
    cache={}
    for j,(k,(i,x,y)) in enumerate(sites.items()):
        left,top=min(max(x-120,2),3598),min(max(y-120,2),1918)
        f.finite.ids=(i,)
        key=(i,left,top)
        if key not in cache:cache[key]=f.finite.cycles(d,(left,top))[i]
        z,b,c=cache[key]
        y0,x0=y-top,x-left
        v=f.sf.image(stores[k][i]);p=f.sf.image(stores['N64'][i])
        if not (0<=x0<240 and 0<=y0<240):
            log('extreme outside guarded crop',k,i,x,y)
            label(14,90+j*206,k+'   Outside guarded reference')
            continue
        rows[k]['cpu']=' '.join(map(str,np.r_[z[y0,x0],b[y0,x0],c[y0,x0]].astype(int)))
        log('physical peak',k,i,x,y,p[y,x],v[y,x],z[y0,x0],b[y0,x0],c[y0,x0])
        h=90+j*206
        label(14,h,k+'   '+labels[k[0]],20);label(14,h+35,f'Pose {i}   ({x}, {y})')
        for m,q in enumerate([p[top:top+240,left:left+240],v[top:top+240,left:left+240],z]):
            xx=278+240*m
            a0=min(max(x0-78,0),84);b0=min(max(y0-78,0),84)
            im.paste(Image.fromarray(q[b0:b0+156,a0:a0+156].astype('u1')),(xx,h))
            pen.rectangle((xx+x0-a0-4,h+y0-b0-4,xx+x0-a0+4,h+y0-b0+4),outline='#e5b94a')
            label(xx,h+162,'RGB  '+' '.join(map(str,q[y0,x0].astype(int))),15)
    ref.adapter=lambda:old
    compact_plate(im,rows,list(sites)).save(a.plate)

def compact_plate(im,rows,modes):
    # One actual native crop per distinct peak observation. A shared
    # peak value does not imply that the surrounding pixels match.
    from PIL import Image,ImageDraw
    groups={}
    for j,k in enumerate(modes):
        key=(rows[k]['site'],rows[k]['rgb'])
        groups.setdefault(key,[]).append((j,k))
    out=Image.new('RGB',(im.width,90+206*len(groups)),'#101827')
    out.paste(im.crop((0,0,im.width,90)),(0,0))
    pen=ImageDraw.Draw(out)
    for i,g in enumerate(groups.values()):
        y=90+206*g[0][0];h=90+206*i
        out.paste(im.crop((0,y,im.width,y+206)),(0,h))
        if len(g)>1:
            label='Same peak in '+', '.join(k for _,k in g[1:])
            pen.text((14,h+72),label,font=f.sf.font(15),fill='#b8cee3')
    return out

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('check','stages','time','images','audit'))
    p.add_argument('scene',choices=('town','second'))
    p.add_argument('--modes',default=default)
    p.add_argument('--prior-policy',action='store_true')
    p.add_argument('--expansion',default='pd')
    p.add_argument('--table',type=Path)
    p.add_argument('--plate',type=Path)
    a=p.parse_args()
    modes=a.modes.split()
    track,xy=setup(d,a,modes)
    sha=comparison.fingerprint(run.files(d/'engine'))
    rows={}
    if a.table and a.table.exists():
        with a.table.open() as h:
            rows={r.pop('mode'):r for r in csv.DictReader(h)}
    for k in modes:
        code=comparison.fingerprint(run.files(exe(d,k).parent))
        if k in rows:need(rows[k]['build']==code,'build drift')
        rows.setdefault(k,dict(scene=a.scene,build=code))
    log('engine',sha,'expansion',a.expansion)
    if a.action=='time':
        for k,r in timing(d,modes,track).items():rows[k].update(r)
    elif a.action=='check':return check(d,track)
    elif a.action=='stages':rows=stages(d,modes)
    elif a.action=='audit':
        from collective_audit import audit
        rows=audit(d,modes)
    elif a.action=='images':images(d,a,modes,track,xy,rows)
    if a.table:M.table(a.table,rows)
if __name__=='__main__':sys.exit(scratch.managed(main))
