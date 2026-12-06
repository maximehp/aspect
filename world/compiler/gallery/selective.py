"""Reproduce the SDK's depth-only selection strategy with secondary hit attributes."""
import shutil
from pathlib import Path

def install(build):
    p=Path(build)/'world.metal'
    src=p.read_text()
    old='q.reset(ray(origin,w,.0002f,limit),scene,255,params);'
    if src.count(old)!=1:raise ValueError('review landing interval')
    shifted='q.reset(ray(origin,w,max(.0002f,as_type<float>(as_type<uint>(nearest.distance)-1u)),limit),scene,255,params);'
    p.write_text('#define FIRST_LANDINGS 1\n'+src.replace(old,shifted))

def timing(t,d):
    from study import world,N,csv,np
    samples={k:[] for k in ('sector','tight','quad','adaptive')}
    for j,keys in enumerate((samples,reversed(samples))):
        for k in keys:
            out=d/f'time-{k}-{j}'
            world(d,k,out,N,scene=t/k,query=True)
            rows=list(csv.DictReader((out/'frames.csv').open()))
            dt=np.diff([float(rows[0]['begin_us']),*[float(r['done_us']) for r in rows]])/1000
            samples[k].extend(dt)
    for k,x in samples.items():
        print(k,np.mean(x),1000/np.mean(x),np.quantile(x,[.95,.99,1],method='inverted_cdf'))

def compare(t):
    from study import world,np,Image,rms,tempfile
    with tempfile.TemporaryDirectory(dir=t) as tmp:
        d=Path(tmp)
        shutil.copytree(t/'build',d/'build')
        install(d/'build')
        timing(t,d)
        def pair(folder):
            return np.stack([np.asarray(Image.open(folder/f'{i:06d}.png').convert('RGB'),dtype='i2') for i in (0,1)])
        for k in ('sector','tight','quad','adaptive'):
            world(d,k,d/k,2,(0,1),scene=t/k,query=True)
            delta=pair(d/k)-pair(t/('pic-'+k))
            print('selective minus full',k,rms(delta),rms(np.diff(delta,axis=0)),np.max(abs(delta)),
                  (np.max(abs(delta),axis=3)>16).sum())
