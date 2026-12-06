"""Paired native World 36 experiments. No build or frame survives the run."""
import sys,os
sys.dont_write_bytecode=True
from reach_frames import *
import shared_walk,reach_sector
def frozen(d,src):
    import persistent
    e=d/'frozen';e.mkdir()
    for name in run.files(src):shutil.copy2(src/name,e/name)
    persistent.prior_policy(e)
    need(M.comparison.fingerprint(run.files(e))=='5524589809c8f921dd97922e2c9676f2f36fa7a0718809d121221707d2948852','source drift')
    return e
modes='o H prefix sector build tile stream scalar hold'.split()
available=modes+'tight pack wide fine slab cursor deep prune clip shell cap lean bare'.split()+list(shared_walk.interventions)
def make(d,k):
    e=d/k;shutil.copytree(d/'engine',e)
    if k=='sector':
        reach_sector.install(e,32)
        M.cached_build(['sh',e/'build.sh'],check=True)
    else:shared_walk.patch(e,k)
    if k in ('pack','wide','slab') or k in shared_walk.interventions:M.cached_build(['sh',e/'build.sh'],check=True)
    run.MODES[k]=flags(64,k)
    return e
def control(k):
    os.environ['ASPECT_SHARED_CONTROL']=str(shared_walk.interventions.get(k,0))
def invoke(d,e,k,out,extra=(),frames='pair',n=2):
    control(k)
    raw=subprocess.check_output([e/'world',*run.MODES[k].split(),'--scene',d/'sphere/scene.json',
        '--frames',d/(frames+'.json'),'--count',str(n),'--out',out,*extra],text=True)
    if k in shared_walk.interventions:
        need('shared_control='+str(shared_walk.interventions[k]) in raw,'wrong intervention')
    need(all(x in raw for x in ('native=3840x2160','reflection=0','glass=0','indirect=disabled','shadow_maps=0')),'optical contract')
    return raw
def timed(d,a):
    powers=[];rows={k:[] for k in a.modes};starts={k:[] for k in a.modes}
    for i,order in enumerate([a.modes,a.modes[::-1]][:a.orders]):
        for k in order:
            path=d/('time'+k+str(i));c={}
            control(k)
            q=run.invoke(d/k/'world',d/'sphere',k,4,0,path,frames=d/'four.json',counters=c)
            power=[x.splitlines()[0].split("'")[1].split()[0] for x in q['power']]
            log('charge',a.scene,k,[x.splitlines()[1].strip() for x in q['power']])
            need(power[0]==power[1],'power changed during draw')
            powers.extend(power)
            if getattr(a,'action',None)=='high':
                import re
                a.charge[k].extend(re.search(r'(\d+)%',x)[1] for x in q['power'])
            r=run.read(path/'frames.csv')
            starts[k].append(float(r[0]['begin_us'])/1e3)
            t=np.diff([float(r[0]['begin_us'])]+[float(x['done_us']) for x in r])/1e3
            rows[k].append((t,[q['gpu'],q['update'],q['launch_first'],q['metal']/1e6,q['rss']/1e6,c.get('domain_compile_us',0)/1e3]))
            log('pass',a.scene,k,i,t.mean(),*power)
    for k,row in rows.items():
        t=np.concatenate([x[0] for x in row])
        log('clock',a.scene,k,*np.round([t.mean(),1000/t.mean(),*np.percentile(t,[50,95]),*np.mean([x[1] for x in row],0)],5))
    log('power states',sorted(set(powers)))
    return rows,starts,sorted(set(powers))

def high(d,a):
    """Later count sensitivity. Leave the registered 64-site comparison untouched."""
    verify=run.verify_profile
    def checked(flags,raw,packet=None):
        verify(flags,raw,packet)
        need('sphere_samples=256 ' in raw and 'reflection=0 gather=0 normals=1 glass=0' in raw
             and 'indirect=disabled' in raw,'wrong high-count profile')
    run.verify_profile=checked
    for k in a.modes:run.MODES[k]=flags(256,k)
    try:
        a.charge={k:[] for k in a.modes}
        clocks,starts,power=timed(d,a)
        rows={}
        for k in a.modes:
            stores=run.invoke(d/k/'world',d/'sphere',k,2,0,d/('early'+k),[0,1],frames=d/'four.json')
            pair=np.stack([stores[0],stores[1]])
            if k=='o':base=pair
            delta=pair.astype('i2')-base
            mag=abs(delta).max(-1)
            j=tuple(map(int,np.unravel_index(mag.argmax(),mag.shape)))
            rms=lambda z:np.sqrt(np.mean(z.astype('f8')**2))
            (t,u),(v,w)=clocks[k]
            times=np.r_[t,v]
            metrics=np.array([u,w])
            cols='mean fps p50 p95 p99 forward reverse gpu update first metal rss assembly startup'.split()
            values=[times.mean(),1000/times.mean(),*np.percentile(times,[50,95,99]),t.mean(),v.mean(),
                    *metrics.mean(0)[:3],*metrics.max(0)[3:5],metrics[:,5].mean(),np.mean(starts[k])]
            rows[k]=dict(scene=a.scene,sites=256,power='/'.join(power),charge=' '.join(a.charge[k]),**dict(zip(cols,np.round(values,6))),
                         changed=np.count_nonzero(mag),peak=mag.max(),spatial=round(rms(delta),8),
                         motion=round(rms(delta[1]-delta[0]),8),poseXY=' '.join(str(i) for i in (j[0],j[2],j[1])),
                         baseRGB=' '.join(map(str,base[j])),currentRGB=' '.join(map(str,pair[j])))
            log('high',k,rows[k])
        if a.table:M.table(a.table,rows)
    finally:run.verify_profile=verify
def stages(d,a):
    for k in a.modes:
        if k=='H':continue
        e=d/k
        marker='            beams.domain.buildCells(cb,a,z,beams.atlas);'
        M.edit(e,'world.mm',marker,'''            boundary(cb,2,begin);
            printf("owner_ms=%.7f\\n",stageGPU[2]);
'''+marker)
        M.cached_build(['sh',e/'build.sh'],check=True)
        path=d/('stage'+k)
        log("stageBegin",a.scene,k,run.power().replace("\n"," "))
        raw=invoke(d,e,k,path,['--stages'],'four',4)
        log("stageEnd",a.scene,k,run.power().replace("\n"," "))
        grid=np.array(re.findall(r'^coverage_gpu_ms=(\S+)',raw,re.M),float)
        owner=np.array(re.findall(r'^owner_ms=(\S+)',raw,re.M),float)
        rest=np.array([float(x['gpu_ms']) for x in run.read(path/'frames.csv')])
        need(len(grid)==len(owner)==len(rest)==4,'missing boundaries')
        log('stage',a.scene,k,*np.round([owner.mean(),grid.mean(),rest.mean(),grid[0],grid[1:].mean()],5))
def pair(d,e,k,tag):
    out=d/tag
    raw=invoke(d,e,k,out,['--save-frame','0','--save-frame','1'])
    return np.stack([run.rgb(out/f'{i:06d}.png') for i in range(2)]),raw
def check(d,a):
    import shared_verify
    base=None
    for k in a.modes:
        q,_=pair(d,d/k,k,'im'+k)
        if k=='o':base=q
        need(base is not None,'put o first')
        reach_sector.diff(a.scene,k,q,base)
        if k in ('o','H','sector','prefix','build','bare'):continue
        e=d/('audit'+k);shutil.copytree(d/k,e)
        shared_verify.install(e)
        y,raw=pair(d,e,k,'check'+k)
        reach_sector.diff(a.scene,k+' audit',y,q)
        shared_verify.report(a.scene,k,raw)
def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=('town','second'))
    p.add_argument('action',choices=['smoke','check','time','stages','all','high'])
    p.add_argument('--table',type=Path,help='new aggregate CSV for the separate high-count check')
    p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    p.add_argument('--modes',nargs='+',choices=available,default=modes)
    p.add_argument('--orders',type=int,choices=[1,2],default=2)
    a=p.parse_args()
    if a.table and (a.action!='high' or a.table.exists()):p.error('choose a new high table')
    if a.action=='high':
        if a.orders!=2:p.error('high requires two orders')
        a.modes=['o','shell','H']
    M.setup(d,a.scene,['N64'],frozen(d,a.src))
    f=run.load(d/'track.json')
    run.put(d/'pair.json',[f[0],f[6]])
    run.put(d/'four.json',[f[i] for i in [0,1,5,6]])
    for k in a.modes:
        e=make(d,k)
        if a.action=='smoke':invoke(d,e,k,d/('smoke'+k),n=1);log('smoke',k)
    binaries={run.sha(d/k/'world') for k in a.modes if k in shared_walk.interventions}
    need(len(binaries)<=1,'intervention executable drift')
    if a.action=='high':return high(d,a)
    if a.action in ('all','time'):timed(d,a)
    if a.action in ('all','check'):check(d,a)
    if a.action in ('all','stages'):stages(d,a)
if __name__=='__main__':sys.exit(scratch.managed(main))
