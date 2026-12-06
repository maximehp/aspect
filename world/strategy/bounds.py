"""Native optical contribution ablation. Only aggregate output survives."""
import argparse, sys
from pathlib import Path
sys.dont_write_bytecode=True
from town import comparison,run,scratch,np,need,common

base=run.MODES['legacy']+' --ordered-landings --optical-effort '
routes=dict(O1=base+'1',O2=base+'2',old=base+'2 --optical-error 4',
            atlas=base+'2 --optical-atlas',bound=base+'2 --optical-atlas --optical-error 4')
run.MODES.update(routes)
rooms=('town_view','first','second')

def clock(t,exe,s):
    power=run.power().splitlines()[0]
    print(power,flush=True)
    data={k:[] for k in routes}
    for j in range(4):
        for k in (list(routes) if j%2==0 else list(routes)[::-1]):
            d=t/f'time{j}-{k}'
            q=run.invoke(exe,s,k,64,0,d)
            need(all(power==a.splitlines()[0] for a in q['power']),'power')
            rr=run.read(d/'frames.csv')
            dt=np.diff([float(rr[0]['begin_us'])]+[float(r['done_us']) for r in rr])/1000
            data[k].append((dt,q))
    for k,rows in data.items():
        dt=np.array([v for v,_ in rows])
        values=lambda key:np.mean([q[key] for _,q in rows])
        print(k,'whole fps low high p95 p99 gpu launch rss device split',
              np.round([dt.mean(),1000/dt.mean(),min(dt.mean(1)),max(dt.mean(1)),
                        *np.percentile(dt,[95,99],method='higher'),values('gpu'),
                        values('launch_first'),values('rss')/1e6,values('metal')/1e6],5),
              common.split(exe,s,None,k,64,t/('split-'+k)),flush=True)
        run.MODES['counts']=routes[k]+' --optical-counts'
        d=t/('counts-'+k)
        run.invoke(exe,s,'counts',64,0,d)
        print(run.load(d/'optical.json'),flush=True)

def images(t,exe,s):
    import hashlib
    poses=(0,1,31,32,62,63)
    frames={k:run.invoke(exe,s,k,64,0,t/('rgb-'+k),poses,paths_only=True) for k in routes}
    for k in routes:
        h=hashlib.sha256()
        for i in poses[:4]:h.update(hashlib.sha256(run.rgb(frames[k][i]).tobytes()).digest())
        print(k,h.hexdigest()[:16],flush=True)
    for i in (0,31):
        error=[]
        for j in (i,i+1):
            error.append(run.rgb(frames['bound'][j]).astype('i2')-run.rgb(frames['O1'][j]))
        print('O1 to joint',i,'pair RMS, max signed change tile RMS',
              np.mean(np.square(error,dtype='f4'))**.5,run.tile(error[1]-error[0]).max())
    for a,b in [('O1','O2'),('O2','old'),('O2','atlas'),('atlas','bound'),('O2','bound')]:
        rows=[]
        for i in poses:
            delta=run.rgb(frames[a][i]).astype('i2')-run.rgb(frames[b][i])
            if i%2:
                rows.append([np.abs(v).max() for v in (prev,delta,delta-prev)]+
                            [np.mean(np.square(v,dtype='f4'))**.5 for v in (prev,delta,delta-prev)])
            prev=delta
        print(a,b,'max peaks and RMS space,space,change',np.max(rows,axis=0),flush=True)

def main(t):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('steps',nargs='+',choices=['clock','images'])
    args=p.parse_args()
    exe=t/'engine/world'
    run.build(exe.parent)
    print('engine',comparison.fingerprint(run.files(exe.parent)),flush=True)
    for room in rooms:
        scene=run.W/'assets'/room
        hashes=run.inputs(scene)
        print(room,comparison.fingerprint(hashes),run.changes(scene,64),flush=True)
        for step in args.steps:
            dict(clock=clock,images=images)[step](t/room,exe,scene)
        need(hashes==run.inputs(scene),'input drift')

if __name__=='__main__':sys.exit(scratch.managed(main))
