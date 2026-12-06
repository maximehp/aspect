"""Shared display, timing and comparison metrics."""
import csv
import numpy as np
from PIL import Image
from inputs import need

def read(p):
    with p.open() as f: return list(csv.DictReader(f))
def rgb(p):
    with Image.open(p) as im:
        need(im.size==(3840,2160),str(p))
        return np.asarray(im.convert('RGB'))
def display(L):
    need(np.isfinite(L).all(),'invalid reference')
    x=(1.65*np.maximum(L,0))**1.24
    return np.rint(255*(x/(.74+x))**(1/2.2)).astype(np.uint8)
def rms(x): return float(np.sqrt(np.mean(np.square(x,dtype=np.float32),dtype=np.float64)))
def summary(x):
    idx=np.unravel_index(np.abs(x).argmax(),x.shape)
    return dict(rms=rms(x),bias=float(np.mean(x,dtype=np.float64)),abs95=float(np.percentile(np.abs(x),95)),
                extreme=float(x[idx]),index=list(map(int,idx)))
def timing(rows):
    b,d=np.array([[float(r[k]) for k in ['begin_us','done_us']] for r in rows]).T
    need(len(d)>=2 and np.all(d>=b) and np.all(b[1:]>=d[:-1]) and np.isfinite([b,d]).all(),'clock')
    t=np.diff(np.r_[b[0],d])/1000
    return dict(n=len(t),first=t[0],mean=float(t.mean()),after_first=float(t[1:].mean()),
                p95=float(np.percentile(t,95)),p99=float(np.percentile(t,99)),maximum=float(t.max()),
                late=int(np.count_nonzero(t>25/6)),pair_mean=float(t[:2].mean()))
def frontier(points):
    def pick(ok,key):
        eligible=[p for p in points if ok(p)]
        return min(eligible,key=key)['tier'] if eligible else None
    q=lambda p:max(p[k]['rms'] for k in ('space','change'))
    t=lambda p:p['clock']['mean']
    return dict(fastest={str(k):pick(lambda p:q(p)<=k,t) for k in [4,8,10,12,16,24,32,64]},
                best={str(k):pick(lambda p:t(p)<=k,q) for k in [25/6,1000/120,1000/60,33.333,100,500,1000]})
