"""Research oracle for the two strip orders with a fixed native studio lamp drive.

uv run --with numpy --with scipy research/lighting/four-edge-orders.py [--step .005 --physical-only]
Spatial cells and polynomial reciprocals occur only in this verification.
"""
import argparse
import importlib.util
import json
import resource
from pathlib import Path
from time import perf_counter

import numpy as np
from numpy.polynomial.chebyshev import chebinterpolate
from scipy import fft, special
from scipy.sparse.linalg import LinearOperator, cg

spec = importlib.util.spec_from_file_location("strip", Path(__file__).with_name("cavity-strip-studio.py"))
strip = importlib.util.module_from_spec(spec)
spec.loader.exec_module(strip)
parser = argparse.ArgumentParser()
parser.add_argument("--step", type=float, default=.01)
parser.add_argument("--physical-only", action="store_true")
args = parser.parse_args()
step = args.step
start = perf_counter()
q, h = strip.q, strip.h
scene = strip.studio(24)
x = -3.4 + step * (.5 + np.arange(round(6.8 / step)))
y = step * (.5 + np.arange(round(3.7 / step)))
X, Y = np.meshgrid(x, y, indexing="ij")
f = np.zeros_like(X)
for i in range(4):
    for j in range(4):
        # Chunk only the original lamp visibility test to limit scratch storage.
        for s in range(0, len(x), 64):
            xx = X[s:s+64] + step * ((i + .5) / 4 - .5)
            yy = Y[s:s+64] + step * ((j + .5) / 4 - .5)
            f[s:s+64] += strip.clear_wall(xx, yy, scene) * strip.rw * 30 * 5.6 / (
                5.6**2 + (xx+5.5)**2 + (yy-3.95)**2)**1.5 / 16
shape = tuple(fft.next_fast_len(2*n) for n in f.shape)
delta = [np.minimum(np.arange(n), n-np.arange(n))*step for n in shape]
def kernel(dx, dy):
    return step**2 * h**2 / (np.pi*(h**2+dx**2+dy**2)**2)
fk = fft.rfft2(kernel(delta[0][:,None],delta[1][None,:]))
def leg(a):
    return fft.irfft2(fft.rfft2(a, s=shape)*fk, s=shape)[:len(x),:len(y)]
lamp = strip.rp*leg(f)
point_kernel = strip.rp*kernel(X+.609,Y-.961)
cache = {}
def strip_action(n, axis):
    if n not in cache:
        nt, nn = (fft.next_fast_len(round(v / step)) for v in (6, 12))
        mu = h * 2*np.pi*fft.rfftfreq(nt,step)
        k = h * 2*np.pi*fft.rfftfreq(nn,step)
        r = np.hypot(mu[:,None],k)
        m = np.ones_like(r)
        m[r>0] = r[r>0]*special.kv(1,r[r>0])
        bulk = fft.irfft(q*m*m/(1-q*m*m),n=nn,axis=1)[:,:n]
        idx = np.abs(np.subtract.outer(np.arange(n),np.arange(n)))
        sel = mu < 4.5
        tables,_,_ = strip.normal_tables((np.arange(n)+.5)*step/h,n*step/h,mu[sel],q,du=.15,degree=3)
        c = np.stack(tables)
        block = np.ascontiguousarray(bulk[mu<12][:,idx])
        block[:len(c)] += step/h*c
        cache[n] = (nt,block)
    nt, block = cache[n]
    def apply(v):
        a = v if axis==0 else v.T
        u = fft.rfft(a,n=nt,axis=1)
        l = len(block)
        u[:,:l] += np.einsum("kij,jk->ik", block,u[:,:l],optimize=False)
        b = fft.irfft(u,n=nt,axis=1)[:,:a.shape[1]]
        return b if axis==0 else b.T
    return apply

report = {"step":step,"units":["corner red","physical area integral","projected integral"],
          "lamp_setup_s":perf_counter()-start, "cases":{}}
for mx,my in [(0,0),(1,0),(0,1),(1,1)]:
    ix=np.where((x>-.61-.04*mx)&(x<1.11+.04*mx))[0]
    iy=np.where((y>.96-.04*my)&(y<2.92+.04*my))[0]
    ps=np.ix_(ix,iy)
    g=lamp[ps]
    def embed(v):
        pad=np.zeros_like(f)
        pad[ps]=v
        return pad
    def F(v):
        return q*leg(leg(embed(v)))[ps]
    region=(X[ps]>-.61)&(X[ps]<-.53)&(Y[ps]>.96)&(Y[ps]<1.04)
    depth=.02*np.sqrt(1-.005**2)+.005*(X[ps]-.25)
    weight=(.02/depth)**3
    def obs(p):
        return [float(np.sum(point_kernel*(f+strip.rw*leg(embed(p))))),
                float(step**2*np.sum(p[region])),float(step**2*np.sum((p*weight)[region]))]
    r={}
    t=perf_counter()
    A=LinearOperator((g.size,g.size),matvec=lambda z:(z.reshape(g.shape)-F(z.reshape(g.shape))).ravel())
    ref,info=cg(A,g.ravel(),rtol=1e-11)
    assert info==0
    r['physical']=obs(ref.reshape(g.shape))
    r['physical_s']=perf_counter()-t
    if not args.physical_only:
        for axis,key in enumerate(['x_first','y_first']):
            t=perf_counter()
            B=strip_action(g.shape[axis],axis)
            extent=q/(1-q)
            def scaled(v):
                b=B(v)
                return 2/extent*(b-F(b)-v)-v
            co=chebinterpolate(lambda z:1/(1+extent*(1+z)/2),20)
            a,b=g,scaled(g)
            z=co[0]*a+co[1]*b
            for v in co[2:]:
                a,b=b,2*scaled(b)-a
                z+=v*b
            p=B(z)
            r[key+'_build_s']=perf_counter()-t
            t=perf_counter()
            r[key]=obs(p)
            r[key+'_observe_s']=perf_counter()-t
            r[key+'_bulk_strip_only']=obs(B(g))
            r[key+'_rel_residual']=float(np.linalg.norm(p-F(p)-g)/np.linalg.norm(g))
            assert max(abs(np.array(r[key])-r['physical']))<2e-8
    report['cases'][str(mx)+str(my)]=r
for key in ('physical',) if args.physical_only else ('physical','x_first','y_first'):
    c=report['cases']
    report[key+'_mixed']=(np.array(c['11'][key])-c['10'][key]-c['01'][key]+c['00'][key]).tolist()
report.update(elapsed_s=perf_counter()-start,peak_rss_native_units=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              strip_table_bytes=sum(b.nbytes for _,b in cache.values()))
print(json.dumps(report,indent=2))
