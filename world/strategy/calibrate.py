"""Paired Town specialization check. Timing and replay can run separately."""
import argparse, hashlib, sys, tempfile
from pathlib import Path
sys.dont_write_bytecode=True
from town import run,comparison,scratch,scene,np,need,ids

sizes=(128,512,1024)
def modes(s):
    a,b=f'D{s}',f'O{s}'
    run.MODES[a]=run.MODES['legacy']+f' --shadow-size {s}'
    run.MODES[b]=run.MODES[a]+' --optical-effort 1'
    return a,b

def timing(t,exe):
    data={k:[] for s in sizes for k in modes(s)}
    for i in range(8):
        r=i//2%3
        for s in sizes[r:]+sizes[:r]:
            for k in modes(s)[::(-1)**i]:
                d=t/f'time-{i}-{k}'
                q=run.invoke(exe,scene,k,64,0,d)
                need(all('AC Power' in p for p in q['power']),'power')
                rows=run.read(d/'frames.csv')
                dt=np.diff([float(rows[0]['begin_us'])]+[float(x['done_us']) for x in rows])/1000
                data[k].append((dt,q))
    print(q['device'])
    rates={}
    for k,series in data.items():
        a=np.stack([x for x,q in series])
        def col(n):return np.array([q[n] for x,q in series])
        launch=col('launch_first')
        rates[k]=[a.mean(1),a[:,1:].mean(1),*[launch/n+(1-1/n)*a[:,1:].mean(1) for n in (64,14400)]]
        print(k,'ms fps range tails warm GPU start RSS Metal',a.mean(),1000/a.mean(),
              a.mean(1).min(),a.mean(1).max(),np.percentile(a,[95,99],method='higher'),
              *[x.mean() for x in (rates[k][1],col('gpu'),launch)],col('rss').max()/1e6,col('metal').max()/1e6)
    for s in sizes:
        a,b=modes(s)
        for label,d,o in zip(('all','warm','64','14400'),rates[a],rates[b]):
            print(s,label,d.mean(),o.mean(),d.mean()/o.mean(),(d/o).min(),(d/o).max(),sum(d>o),
                  'paired',np.round(d/o,4))
    print('timing done',flush=True)

def error(i,d):
    """Sparse RGB error and worst aligned 120-pixel tile, all in display codes."""
    channels=np.flatnonzero(d)
    pixels=channels//3
    values=d.ravel()[channels].astype(float)
    squares=values**2
    tiles=(pixels//3840//120)*32+(pixels%3840)//120
    sums=np.bincount(tiles,weights=squares,minlength=576)
    y,x=divmod(sums.argmax(),32)
    return (len(np.unique(pixels)),float(squares.sum()),int(abs(values).max(initial=0)),
            float(np.sqrt(squares.sum()/d.size)),float(np.sqrt(sums.max()/(120**2*3))),
            i,int(120*x),int(120*y))

def images(t,exe,s,flip):
    print('map',s,flush=True)
    routes=modes(s)
    files=[run.invoke(exe,scene,k,64,0,t/k,range(64),paths_only=True) for k in routes]
    spatial,change=[],[]
    reference_poses=hashlib.sha256()
    for i in range(64):
        a,b=[run.rgb(f[i]) for f in files]
        need(a.shape==b.shape==(2160,3840,3),'native')
        if i in ids:
            reference_poses.update(hashlib.sha256(b.tobytes()).digest())
        if i in (*ids,63):
            for k,x in zip(routes,(a,b)):
                cold=run.invoke(exe,scene,k,1,i,t/f'cold-{k}-{i}',[i])[i]
                print('cold',k,error(i,x.astype('i2')-cold))
        if flip and i in ids:
            from town_review import measures
            e=measures(a,b)
            tiles=e.reshape(18,120,32,120).mean((1,3),dtype=float)
            print('direct FLIP mean, peak, worst tile',e.mean(dtype=float),e.max(),tiles.max())
        d=a.astype('i2')-b
        spatial.append(error(i,d))
        if i:change.append(error(i,d-prev))
        prev=d
    print('O1 reference pose fingerprint',reference_poses.hexdigest()[:16])
    for name,rows in [('spatial',spatial),('change',change)]:
        r=np.array(rows)
        print(name,'changed pooled peak worst-frame worst-tile pose x y',int(r[:,0].sum()),
              np.sqrt(r[:,1].mean()/d.size),*r[:,2:4].max(0),*r[r[:,4].argmax(),4:],flush=True)

def main(t):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('time','images'))
    parser.add_argument('--flip',action='store_true')
    args=parser.parse_args()
    exe=t/'build/world'
    run.build(exe.parent)
    h=run.inputs(scene)
    print(comparison.fingerprint(run.files(exe.parent)),comparison.fingerprint(h),run.changes(scene,64),flush=True)
    if args.stage=='time':timing(t,exe)
    else:
        for s in sizes:
            with tempfile.TemporaryDirectory(dir=t) as d:images(Path(d),exe,s,args.flip)
    need(h==run.inputs(scene),'input drift')

if __name__=='__main__':sys.exit(scratch.managed(main))
