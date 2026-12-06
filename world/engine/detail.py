"""Optimistic LOD opportunity in coherent material-local clusters. No rendered approximation."""
import json
from pathlib import Path
import sys
import numpy as np

scene = Path(sys.argv[1]).resolve()
root = scene.parent
s = json.loads(scene.read_text())
frames = json.loads((root/'frames.json').read_text())
ids = list(map(int, sys.argv[2:]))
v = np.memmap(root/s.get('vertices','vertices.bin'), dtype='<f4', mode='r').reshape(-1,8)[:,:3]
ix = np.memmap(root/s.get('indices','indices.bin'), dtype='<u4', mode='r')
limits = np.array([.25, .5, 1., 2., 4.])
stats = np.zeros((len(ids), 3+len(limits)), dtype=np.int64)


def spread(x):
    out = np.zeros_like(x)
    for i in range(10):
        out |= ((x >> i) & 1) << (3*i)
    return out


for d in s['draws']:
    # The smallest eligible group gives the most permissive AABB bound.
    # Larger nested groups contain their children and cannot lower that bound.
    p = v[ix[d['first']:d['first']+d['count']]].reshape(-1,3,3)
    c = p.mean(axis=1)
    unit = (c-c.min(0))/np.maximum(np.ptp(c,axis=0),1e-12)
    code = spread((unit*1023).astype(np.uint32))
    order = np.argsort(code[:,0] | code[:,1]<<1 | code[:,2]<<2, kind='stable')
    q = np.arange(0,len(p),4)
    size = np.diff(np.r_[q,len(p)])
    lo = np.minimum.reduceat(p.min(axis=1)[order],q).astype(float)
    hi = np.maximum.reduceat(p.max(axis=1)[order],q).astype(float)
    half = (hi-lo)/2
    for j,k in enumerate(ids):
        f = frames[k]
        centre = lo+half+np.asarray(f['offsets'][d['object']])-f['eye']
        a,b,c = (np.array(f[key],float) for key in ('right','up','forward'))
        basis = np.stack([a*(1920/(a@a)), b*(1080/(b@b)), c],axis=1)
        mid = centre@basis
        rad = half@abs(basis)
        near = mid[:,2]-rad[:,2]
        far = mid[:,2]+rad[:,2]
        xyz = (mid[:,:2]-rad[:,:2], mid[:,:2]+rad[:,:2])
        z = (np.maximum(near,.02)[:,None],np.maximum(far,.02)[:,None])
        left = np.minimum(xyz[0]/z[0],xyz[0]/z[1])
        right = np.maximum(xyz[1]/z[0],xyz[1]/z[1])
        screen = np.array([1920,1080])
        visible = (far>=.02) & ((left<=screen)&(right>=-screen)).all(axis=1)
        safe = visible & (near>.02) & ((left>=-screen)&(right<=screen)).all(axis=1)
        empty = safe & (np.ceil(left-.52)>right-.48).any(axis=1)
        width = (right-left).max(axis=1)
        stats[j,:3] += [size[visible].sum(),visible.sum(),size[empty].sum()]
        for h,t in enumerate(limits):
            ok = safe & ~empty & (width<=t)
            stats[j,3+h] += (size[ok]-1).sum()
print('pose admittedTriangles clusters emptyTriangles additionalSavingsIfOneProxyPerClusterAt',limits)
for k,row in zip(ids,stats):
    print(k,*row)
