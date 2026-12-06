"""Paid native receiver-policy trials, all scratch managed on exit."""
import sys
sys.dont_write_bytecode=True
import re,shutil
from pathlib import Path
import collective as c,external_ray as x,shared_walk
from collective import run,M,f,need,np,log,scratch,argparse,comparison
bits=dict(A='auto',C='visibility',H='plane',F='fixed',O='setup',K='prefix',X='raw',Y='free',h='flatfixed',x='rawfixed')
labels=dict(E=1,Q=2,V=3,M=4,P=5,D=6,B=7)
def options(k):
    v,n=k[0],k[1:]
    if v in 'ijkr':return c.options('N'+n)+' --optical-policy 4'
    if v in bits:
        need(n=='64','chain rule bank uses 64 sites')
        return c.options('N64')+' --optical-policy 4'
    if v=='G':
        flags=f.sf.options('J',int(n))
        return flags if '--no-reflect' in flags else flags+' --no-reflect --no-glass'
    if v=='W':return c.options(k)+' --collective-limit 524288'
    if v=='Z':return c.domain_law.options(33,int(n))+' --no-reflect --no-glass'
    if v in 'SNL':return c.options(k)
    mode=labels[dict(R='E',T='B',U='P',J='M').get(v,v)]
    return c.options('N'+n)+' --optical-policy '+str(mode)
def exe(d,k):
    return d/(k[0] if k[0] in 'GWijkr' or k[0] in bits else 'walk' if k[0] in 'RTUJ' else 'engine')/'world'
def prepare(d,a,modes):
    f.binary=exe
    if a.scene in ('town','second'):
        track,xy=f.setup(d,a.scene,[])
    else:
        x.packet(d,a.scene,False,a.packet)
        run.build(d/'engine')
        track=tuple(range(4));xy=x.box[a.scene]
        run.put(d/'track.json',run.load(d/'sphere/frames.json'))
    if any(k[0] in 'RTUJ' for k in modes):
        shutil.copytree(d/'engine',d/'walk')
        shared_walk.patch(d/'walk',a.walk)
        if any(run.files(d/'engine').get(k)!=v for k,v in run.files(d/'walk').items() if not k.endswith('.metal')):
            c.persistent.host(d/'walk/world')
    for key in sorted(set(k[0] for k in modes)&set('ijkr')):
        e=d/key;shutil.copytree(d/'engine',e)
        # Same residual loop as M. i removes both substitutions, j
        # keeps only the coefficient path and k only Warp32.
        if key=='i':
            M.edit(e,'policy.metal','#define REDUCE_MATERIAL (OPTICAL_POLICY==1 || OPTICAL_POLICY==2 || OPTICAL_POLICY==4 || OPTICAL_POLICY==6)',
                   '#define REDUCE_MATERIAL 0')
        elif key=='r':
            M.edit(e,'domain.metal','if(!shape)return policyResidual(','if(!shape&&bounded)return policyResidual(')
        elif key=='j':
            M.edit(e,'domain.metal','#if OPTICAL_POLICY!=2 && EMITTER_COUNT>=64','#if 0')
        else:
            M.edit(e,'domain.metal','if(shape!=2&&EMITTER_COUNT>=16&&a.nv>.04f)','if(false)')
    import policy_bits
    for label in sorted(set(k[0] for k in modes)&set(bits)):
        shutil.copytree(d/'engine',d/label)
        policy_bits.patch(d/label,bits[label])
    f.variants(d,[k for k in modes if k[0]=='G'])
    if any(k[0]=='W' for k in modes):
        import collective_fan
        collective_fan.install(d,['W64'])
    for k in modes:run.MODES[k]=options(k)
    return track,xy

def power():
    s=run.power()
    return ('AC' if 'AC Power' in s.splitlines()[0] else 'battery',int(re.search(r'(\d+)%',s)[1]))

def verify_receipts(receipt):
    original=run.verify_profile
    def check(flags,out,packet=None):
        original(flags,out,packet)
        need('reflection=0 gather=0 normals=1 glass=0' in out and 'indirect=disabled' in out,'wrong optical path')
        if '--optical-policy' in flags:
            value=flags[flags.index('--optical-policy')+1]
            need(re.findall(r'optical_policy=(\d+)',out)==[value],'wrong receiver selection')
        if '--collective' in flags:
            jobs=np.array(re.findall(r'arc_attempted=(\d+) arc_queued=(\d+)',out),int)
            need(len(jobs)>0 and (jobs[:,0]==jobs[:,1]).all(),'conditional queue overflow')
        receipt.clear()
        for k,v in re.findall(r'\b(chains|bent|reversed|degenerate|proposal_links)=(\d+)',out):receipt[k]=int(v)
        match=re.search(r'domain_compile_us=.*? bytes=(\d+)',out)
        if match:receipt['domainBytes']=int(match[1])
    run.verify_profile=check

def timing(d,a,modes,track,rows,receipt):
    runs={k:[] for k in modes}
    n=min(a.frames,len(track))
    for i,order in enumerate((modes,modes[::-1])):
        for k in order:
            out=d/f't{i}-{k}'
            counters={}
            state,start=power()
            q=run.invoke(exe(d,k),d/'sphere',k,n,0,out,frames=d/'track.json',counters=counters)
            state2,end=power()
            need(state==state2,'power transition')
            data=run.read(out/'frames.csv')
            begin=float(data[0]['begin_us'])
            dt=np.diff([begin]+[float(z['done_us']) for z in data])/1000
            need(abs(dt.mean()-q['mean'])<1e-5,'wrong completion interval')
            values=np.array([q[x] for x in ('gpu','update','launch_first','metal','rss')]+[counters.get('domain_compile_us',0)/1000,begin/1000])
            rows[k].update(receipt)
            log('pass',i,k,state,start,end,round(dt.mean(),3),round(q['gpu'],3))
            runs[k].append((dt,values,state,start,end))
            if not i:continue
            (r,v,state1,start1,_),_=runs[k]
            need(state==state1,'power transition')
            t=np.r_[r,dt]
            z=[t.mean(),1000/t.mean(),*np.percentile(t,[50,95,99]),r.mean(),dt.mean(),
               *((v+values)[:3]/2),*(np.maximum(v,values)[3:5]/1e6),*((v+values)[5:]/2)]
            rows[k].update(zip(f.clock+['pre'],np.round(z,6)))
            rows[k].update(power=state,start=start1,end=end,n=len(t))
            if a.table:M.table(a.table,rows)

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('time','images','audit','stages','check','rebind','still'))
    p.add_argument('scene',choices=('town','second','sponza','first'))
    p.add_argument('--packet',type=Path)
    p.add_argument('--walk',default='tight')
    p.add_argument('--modes',default='S64 N64 E64 Q64 B64 M64 P64 V64 R64')
    p.add_argument('--contact',action='store_true',help='Kitchen pose 7 split-loop isolation')
    p.add_argument('--pair',nargs='+',metavar='MODE')
    p.add_argument('--also-images',default='')
    p.add_argument('--also-audit',default='')
    p.add_argument('--also-stages',default='')
    p.add_argument('--pose',type=int,default=0,help='source pose to capture with still')
    p.add_argument('--frames',type=int,default=16)
    p.add_argument('--table',type=Path)
    p.add_argument('--plate',type=Path)
    a=p.parse_args()
    modes=a.modes.split()
    if a.also_audit or a.also_stages:need(a.table is not None,'combined diagnostics require --table')
    if a.action=='images' or a.also_images:
        need(a.scene in ('town','second'),'use the external packet harness for this scene')
        old=f.sf.options
        f.sf.options=lambda *args,**kwargs:old(*args,**kwargs)+' --no-reflect --no-glass'
    all_modes=list(dict.fromkeys(modes+(['i64'] if a.contact else [])+(a.pair or [])+a.also_images.split()+a.also_audit.split()+a.also_stages.split()))
    track,xy=prepare(d,a,all_modes)
    rows={}
    if a.table and a.table.exists():rows={r.pop('mode'):r for r in run.read(a.table)}
    for k in all_modes:
        sha=comparison.fingerprint(run.files(exe(d,k).parent))
        rows.setdefault(k,dict(scene=a.scene,build=sha))
        need(rows[k]['scene']==a.scene and rows[k]['build']==sha,'source drift')
    log('start',power())
    receipt={}
    if a.action in ('time','images','rebind','still'):verify_receipts(receipt)
    if a.action=='still':
        need(len(modes)==1 and a.plate and a.plate.suffix=='.png' and a.pose in track,
             'request one mode, a tracked pose and a new PNG via --plate')
        k=modes[0];j=track.index(a.pose)
        files=run.invoke(exe(d,k),d/'sphere',k,j+1,0,d/'still',[j],frames=d/'track.json',paths_only=True)
        with a.plate.open('xb') as out:out.write(files[j].read_bytes())
        log('selected native frame',k,a.pose,a.plate)
        return
    if a.action=='time':timing(d,a,modes,track,rows,receipt)
    if a.action=='images' or a.also_images:
        image_modes=a.also_images.split() or modes
        c.labels.update(A='Automatic bits',C='Visibility bits',H='Flat bits',K='Prefix + bits',E='Tile + response',B='Tile',R='Walk + response',M='Response',P='Prefix',V='SIMD')
        c.exe=exe
        c.images(d,a,image_modes,track,xy,rows,'EBRVMACHK')
    elif a.action!='time':
        from policy_audit import diagnose
        rows=diagnose(d,a,modes)
    if a.contact:
        need(a.scene=='second','Kitchen contact control')
        from policy_audit import contact
        rows['i64'].update(contact(d))
    if a.pair:
        base,*others=a.pair
        need(bool(others),'include at least one candidate')
        poses=sorted(set(track[:2]+track[-2:]+track[5:7]))
        x=f.capture(d,base,track,poses)
        for k in others:
            y=f.capture(d,k,track,poses)
            previous=None;changed=peak=motion=0;site=''
            for i in poses:
                u,v=[f.sf.image(z[i]).astype('i2') for z in (x,y)]
                delta=v-u;diff=np.abs(delta).max(2)
                changed+=int((diff>0).sum())
                if diff.max()>peak:
                    peak=int(diff.max());a0,b0=np.unravel_index(diff.argmax(),diff.shape)
                    site=f'{i} {b0} {a0}'
                if previous is not None and previous[0]==i-1:
                    motion=max(motion,int(np.abs(delta-previous[1]).max()))
                previous=i,delta
                if a.scene=='second' and i in (6,7):
                    for key,img in [(base,u),(k,v)]:
                        rows[key]['contact'+str(i)]=' '.join(map(str,img[547,811]))
                    rows[k]['neighborhood'+str(i)]=int(diff[539:556,803:820].max())
            rows[k].update(comparedTo=base,pairChanged=changed,pairPeak=peak,pairMotion=motion,pairSite=site)
            log('paired differences',base,k,poses,changed,peak,motion,site,rows[k].get('contact7'))
    if a.table:M.table(a.table,rows)
    for action,keys in [('audit',a.also_audit),('stages',a.also_stages)]:
        if keys:
            from policy_audit import diagnose
            a.action=action
            data=diagnose(d,a,keys.split())
            M.table(a.table.with_name(a.table.stem+'_'+action+'.csv'),data)
    log('end',power())
if __name__=='__main__':sys.exit(scratch.managed(main))
