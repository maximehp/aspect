"""Restartable paired-frame refinement. A passing diagnostic is not a bound."""
import numpy as np
from render import *
def display(a):
    x=(1.65*a)**1.24
    return 255*(x/(.74+x))**(1/2.2)
def stats(a):
    a=np.abs(a)
    return dict(rms=float(np.mean(a*a)**.5),p99=float(np.quantile(a,.99)),peak=float(a.max()))
def errors(a,b):
    d=a-b
    return dict(spatial=stats(d),temporal=stats(d[1]-d[0]))
def assess(v):
    # [depth, replicate, time, y, x, channel]. Compare independently
    # tone-mapped linear means. Preserve signs until after time subtraction.
    v=v.astype(float)
    if not np.isfinite(v).all() or (v<0).any():raise ValueError('invalid radiance')
    a,b=display(v[:,:,:,:,:,:3])
    mean=display(v[...,:3].mean(axis=1))
    checks=dict(shallow=errors(*a),deep=errors(*b),depth=errors(*mean))
    ok=all(s['rms']<=.25 and s['p99']<=.75 and s['peak']<=1
           for q in checks.values() for s in q.values())
    return dict(checks=checks,passed=ok,linearDepth=errors(*v[...,:3].mean(axis=1)),
                lastTwoPeakLinear=float(v[...,6:9].max()))
def atomic(path,**kw):
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        f=P(tmp)/'tile.npz'
        np.savez_compressed(f,**kw)
        os.replace(f,path)
def refine(exe,doc,identity,i,crop,folder,start,levels,jobs):
    folder.mkdir(parents=True,exist_ok=True)
    history=[];data=[stream(doc,i+t) for t in range(2)]
    for level in range(levels):
        spp=(start*2**level)**2
        key=json.dumps(dict(**identity,first=i,crop=list(map(int,crop)),spp=spp,level=level,depths=[16,24]),sort_keys=True)
        def read(q):
            depth,r,t=q;seed=100000+level*16+4*depth+2*r+t
            file=folder/f'{level}-{depth}-{r}-{t}.npz'
            if not file.exists():
                b=band(exe,data[t],(*crop,),spp,seed,[16,24][depth],13)
                v=np.frombuffer(b,'<f4').reshape(crop[3],crop[2],13)
                atomic(file,key=key,seed=seed,samples=v,digest=sha(b))
            with np.load(file) as f:
                v=f['samples']
                if f['key']!=key or f['seed']!=seed or f['digest']!=sha(v.tobytes()):raise ValueError('checkpoint mismatch')
                return v
        with futures.ThreadPoolExecutor(jobs) as pool:
            arr=np.stack(list(pool.map(read,np.ndindex(2,2,2)))).reshape(2,2,2,crop[3],crop[2],13)
        result=assess(arr);history.append(dict(spp=spp,**result))
        passed=len(history)>=2 and all(h['passed'] for h in history[-2:])
        report=dict(settings=json.loads(key),history=history,stable=passed)
        atomic(folder/'latest.npz',samples=arr,report=json.dumps(report))
        if passed:break
    return report,arr[1,...,:3].mean(axis=0,dtype=float)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=P);p.add_argument('first',type=int);p.add_argument('directory',type=P)
    p.add_argument('--crop',nargs=4,type=int,default=[0,0,3840,2160])
    for k,v in dict(tile=16,start=8,levels=5,jobs=6).items():p.add_argument('--'+k,type=int,default=v)
    a=p.parse_args();x,y,w,h=a.crop
    if min(x,y)<0 or min(w,h,a.tile,a.start,a.levels)<1 or x+w>3840 or y+h>2160:raise ValueError('extent')
    b=a.input.read_bytes();doc=json.loads(b);a.directory.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        exe=P(tmp)/'trace';compile_to(exe)
        ident=dict(input=sha(b),source=sha(src.read_bytes()),driver=sha(P(__file__).read_bytes()),reader=sha(P(__file__).with_name('render.py').read_bytes()))
        reports=[];out=np.empty((2,h,w,3),'<f4')
        for j in range(0,h,a.tile):
            for k in range(0,w,a.tile):
                crop=(x+k,y+j,min(a.tile,w-k),min(a.tile,h-j))
                with tempfile.TemporaryDirectory(dir=tmp) as tile:
                    report,v=refine(exe,doc,ident,a.first,crop,P(tile),a.start,a.levels,a.jobs)
                reports.append(report);out[:,j:j+a.tile,k:k+a.tile]=v
        for t in range(2):out[t].tofile(a.directory/f'{a.first+t}.rgb')
        (a.directory/'report.json').write_text(json.dumps(dict(crop=a.crop,stable=all(r['stable'] for r in reports),tiles=reports))+'\n')
if __name__=='__main__':main()
