"""Native direct-only contact learning. Disposable builds and publication-sized aggregates."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import argparse,shutil,re
import policy as p,progress_build as b
from policy import M,c,f,run,np,need,log,scratch,comparison
labels=dict(D='bank',J='seed',Y='immediate',L='joint',K='integral',Z='late',O='head',A='local',P='response',H='response',T='conditional')
def tag(k):return ("cold-" if k[0].islower() else "warm-")+k
def active(k):return k[0].upper() in labels
def exe(d,k):
    if k=='U64':return d/'responseOnly/world'
    return d/('learn'+k[0].upper())/'world' if active(k) else p.exe(d,k)
def prepare(d,a,modes):
    a.walk='shell'
    track,xy=p.prepare(d,a,[k for k in modes if not active(k) and k!='U64'])
    for k in modes:
        if k=='U64':
            e=exe(d,k).parent
            shutil.copytree(d/'engine',e)
            M.edit(e,'domain.metal','        if(!shape)return policyResidual(scene,g,a,radius,m,bounded,light);','')
            M.edit(e,'domain.metal','if(shape!=2&&EMITTER_COUNT>=16&&a.nv>.04f)','if(shape==1&&EMITTER_COUNT>=16&&a.nv>.04f)')
            run.MODES[k]=p.options('M64')
        if active(k):
            need(k.endswith('64'),'64 nominal sites only')
            e=exe(d,k).parent
            if not e.exists():
                shutil.copytree(d/'engine',e)
                b.patch(e,labels[k[0].upper()])
                if k[0].upper()=="H" or getattr(a,"repair",False):b.repair(e)
            run.MODES[k]=p.options('M64')+(' --empty-history' if k[0].islower() else '')
    f.binary=c.exe=exe
    return track,xy
def capture(d,k,track,poses):
    out=d/('capture'+k)
    keep=[track.index(i) for i in poses]
    files=run.invoke(exe(d,k),d/'sphere',k,len(track),0,out,keep,frames=d/'track.json',paths_only=True)
    try:return {i:files[track.index(i)].read_bytes() for i in poses}
    finally:shutil.rmtree(out)
def motion_plate(path,xy,keys):
    """Consume the already rendered 5→6 physical pair before scratch cleanup."""
    from PIL import Image,ImageDraw
    keep=[k for k in ('N64','O64','P64','L64','K64') if k in keys]
    originals=c.compare,f.finite.cycles
    patches={}
    def compare(d,a,stores,sites,rows):
        x,y=xy
        for k in keep:
            for i in (5,6):
                patches[k,i]=f.sf.image(stores[k][i])[y:y+240,x:x+240].astype('u1')
        # Isolate the analytic correction, the extra clearance and
        # the contact engine under the same complete response rule.
        for k,b in [('K64','T64'),('L64','Y64'),('P64','U64')]:
            if k not in stores or b not in stores:continue
            peak=motion=changed=large=0;last=None
            for i in sorted(stores[k]):
                x=f.sf.image(stores[b][i]);y=f.sf.image(stores[k][i]);diff=y-x
                if last and last[0]==i-1:motion=max(motion,int(abs(diff-last[1]).max()))
                last=(i,diff)
                v=abs(diff).max(2);changed+=np.count_nonzero(v);large+=np.count_nonzero(v>32)
                if v.max()>peak:
                    peak=int(v.max());j,h=np.unravel_index(v.argmax(),v.shape)
                    hit=i,int(h),int(j)
                    colours=np.r_[x[j,h],y[j,h]]
            rows[k].update(paired=b,pairPeak=peak,pairMotion=motion,pairChanged=changed,pairLarge=large)
            if peak:
                i,h,j=hit;left=min(max(2,h-120),3598);top=min(max(2,j-120),1918)
                rows[k]['pairSite']=' '.join(map(str,hit))
                if left<=h<left+240 and top<=j<top+240:
                    ref=f.finite.common.ref;old=ref.adapter
                    src=old();need('if not a.cpu:' in src,'CPU selector')
                    try:
                        ref.adapter=lambda:src.replace('if not a.cpu:',"c.device='CPU'\nif False:")
                        f.finite.ids=(i,)
                        patch=originals[1](d,(left,top))[i]
                        colours=np.r_[colours,patch[:,j-top,h-left].ravel()]
                    finally:ref.adapter=old
                rows[k]['pairRGB']=' '.join(map(str,colours.astype(int)))
        originals[0](d,a,stores,sites,rows)
    def cycles(d,box):
        q=originals[1](d,box)
        if box!=xy or tuple(f.finite.ids)!=(5,6):return q
        frames=[]
        for i in (5,6):
            im=Image.new('RGB',(252*(len(keep)+1),322),'#101827')
            pen=ImageDraw.Draw(im)
            pen.text((8,10),f'Native 4K crops at ({xy[0]}, {xy[1]})    •    pose {i}    •    slowed two-state diagnostic, 0.8 s per state',font=f.sf.font(18))
            for j,k in enumerate(keep+['Cycles']):
                title=('36 baseline' if k=='N64' else 'Cycles 512 paths' if k=='Cycles' else k+'   '+labels[k[0]])
                pen.text((8+j*252,44),title,font=f.sf.font(16))
                a=patches[k,i] if k in keep else q[i][0].astype('u1')
                im.paste(Image.fromarray(a),(8+j*252,74))
            frames.append(im)
        frames[0].save(path,save_all=True,append_images=frames[1:],duration=800,loop=0)
        return q
    c.compare=compare
    f.finite.cycles=cycles
def timing(d,a,modes,track,rows,receipt):
    n=min(a.frames,len(track))
    runs={k:[] for k in modes}
    for i,order in enumerate((modes,modes[::-1])[:a.orders]):
        for k in order:
            out=d/f't{i}-{tag(k)}';counters={};receipt.clear()
            state,start=p.power()
            q=run.invoke(exe(d,k),d/'sphere',k,n,0,out,frames=d/'track.json',counters=counters)
            state2,end=p.power()
            need(state==state2,'power transition')
            data=run.read(out/'frames.csv')
            begin=float(data[0]['begin_us'])
            dt=np.diff([begin]+[float(z['done_us']) for z in data])/1000
            need(abs(dt.mean()-q['mean'])<1e-5,'wrong completion interval')
            values=np.array([q[x] for x in ('gpu','update','launch_first','metal','rss')]+[counters.get('domain_compile_us',0)/1000,begin/1000])
            rows[k].update(receipt)
            log('pass',i,k,state,start,end,round(dt.mean(),3),round(q['gpu'],3))
            runs[k].append((dt,values,state,start,end))
            if len(runs[k])!=a.orders:continue
            (r,v,state1,start1,_)=runs[k][0]
            need(state==state1,'power transition')
            t=np.concatenate([x[0] for x in runs[k]])
            z=[t.mean(),1000/t.mean(),*np.percentile(t,[50,95,99]),r.mean(),dt.mean(),
               *((v+values)[:3]/2),*(np.maximum(v,values)[3:5]/1e6),*((v+values)[5:]/2)]
            row=rows[k];row.update(zip(f.clock+['pre'],np.round(z,6)))
            row.update(power=state,start=start1,end=end,n=len(t))
            clocks=t.reshape((-1,n))
            first=clocks[:,:4].ravel()
            row.update(prefix=round(first.mean(),6),prefixFPS=round(1000/first.mean(),6),prefix95=round(np.percentile(first,95),6))
            mean=clocks.mean(0)
            for label,q in [('cold',mean[:1]),('next',mean[1:2]),('early',mean[1:4]),('late',mean[4:8]),('tail',mean[8:])]:
                if len(q):row[label]=round(q.mean(),6)
            if a.table:M.table(a.table,rows)
def main(d):
    t=argparse.ArgumentParser(description=__doc__)
    t.add_argument('scene',choices=('town','second','first','sponza'))
    t.add_argument('--repair-screen',action='store_true',help='after paired P64/H64 clocks compare whole native Kitchen images')
    t.add_argument('--repair',action='store_true',help='route simple O/P arcs through the guarded split sweep')
    t.add_argument('--packet',type=Path)
    t.add_argument('--modes',default='N64 D64')
    t.add_argument('--frames',type=int,default=16)
    t.add_argument('--audit-frames',type=int)
    t.add_argument('--stress-audit',action='store_true')
    t.add_argument('--orders',type=int,choices=(1,2),default=2)
    t.add_argument('--table',type=Path)
    t.add_argument('--plate',type=Path)
    t.add_argument('--still',type=int,help='write one native PNG via --plate, replaying prior track states')
    t.add_argument('--screen',default='')
    for k in ('audit','images','edits','stages','queries','returns'):t.add_argument('--'+k,default='')
    a=t.parse_args()
    modes=a.modes.split()
    extra=[getattr(a,x).split() for x in ('audit','images','edits','stages','queries','returns')]
    union=list(dict.fromkeys(modes+a.screen.split()+sum(extra,[])))
    if a.repair:need(set(union)<={"O64","P64"},"repair is scoped to O64/P64")
    track,xy=prepare(d,a,union)
    rows={}
    if a.table and a.table.exists():rows={r.pop('mode'):r for r in run.read(a.table)}
    for k in union:
        sha=comparison.fingerprint(run.files(exe(d,k).parent))
        rows.setdefault(k,dict(scene=a.scene,build=sha))
        need(rows[k]['scene']==a.scene and rows[k]['build']==sha,'source drift')
    log('start',p.power())
    receipt={}
    p.verify_receipts(receipt)
    old=run.verify_profile
    def check(flags,out,packet=None):
        old(flags,out,packet)
        m=re.search(r'progress_bytes=(\d+)',out)
        if m:
            need(('empty_history='+str(int('--empty-history' in flags))) in out,'history mode')
            receipt.update(historyBytes=int(m[1]))
    run.verify_profile=check
    if a.still is not None:
        need(len(modes)==1 and a.plate and a.plate.suffix=='.png' and a.still in track,'one mode, valid pose and --plate new.png required')
        k=modes[0];j=track.index(a.still)
        files=run.invoke(exe(d,k),d/'sphere',k,j+1,0,d/'still',[j],frames=d/'track.json',paths_only=True)
        with a.plate.open('xb') as out:out.write(files[j].read_bytes())
        log('native pose',k,a.still,'states consumed',j+1)
        return
    if a.stress_audit:
        if a.table:M.table(a.table,rows)
        import progress_audit
        need(not modes and (a.audit or a.queries) and not (a.images or a.stages or a.edits),'stress audit only')
        run.put(d/'track.json',progress_audit.dynamic(run.load(d/'track.json')))
    timing(d,a,modes,track,rows,receipt)
    if a.repair_screen:
        need(a.scene=='second' and modes==['P64','H64'] and not a.repair,'use standard Kitchen P64 H64 pair')
        import progress_effect
        rows['H64'].update(progress_effect.scan(d,track,a.plate))
        if a.table:M.table(a.table,rows)
    if a.screen:
        import progress_audit
        data=progress_audit.screen(d,a.screen.split(),a)
        if a.table:M.table(a.table.with_name(a.table.stem+'_screen.csv'),data)
    if a.images:
        need(a.scene in ('town','second'),'use site screen for external packet')
        f.capture=capture
        orig=f.sf.options
        f.sf.options=lambda *args,**kw:orig(*args,**kw)+' --no-reflect --no-glass'
        c.labels.update(labels,U='Response only')
        c.labels['H']='Guarded response'
        c.labels.update({k.lower():'empty '+v for k,v in labels.items()})
        # Match generations, including display crops selected only after
        # the independent predeclared sites were frozen.
        if a.scene=='second':
            original=c.compare
            def compare(root,args,stores,sites,data):
                ref=f.finite.common.ref
                old=ref.adapter()
                need('if not a.cpu:' in old,'CPU reference selector')
                ref.adapter=lambda:old.replace('if not a.cpu:',"c.device='CPU'\nif False:")
                try:
                    f.finite.ids=(1,)
                    target=f.finite.cycles(root,(3247,1027))[1]
                    for key,frames in stores.items():
                        v=f.sf.image(frames[1])
                        data[key]['rejoin']=' '.join(map(str,np.r_[v[1147,3367],*[x[120,120] for x in target]].astype(int)))
                        data[key]['chain']=' '.join(map(str,v[96,1651].astype(int)))
                finally:ref.adapter=lambda:old
                if sites:original(root,args,stores,sites,data)
            c.compare=compare
        if a.plate:motion_plate(a.plate.with_name(a.plate.stem+'-motion.png'),xy,a.images.split())
        c.images(d,a,a.images.split(),track,xy,rows,''.join(labels)+'U')
        if a.table:M.table(a.table,rows)
    for action in ('audit','edits','stages','queries','returns'):
        keys=getattr(a,action).split()
        if not keys:continue
        import progress_audit
        data=getattr(progress_audit,action)(d,keys,a)
        if a.table:M.table(a.table.with_name(a.table.stem+'_'+action+'.csv'),data)
    log('end',p.power())
if __name__=='__main__':sys.exit(scratch.managed(main))
