"""CPU geometry census, ordinary packet pose zero. Use only with trusted World inputs."""
import json
from pathlib import Path
import sys
import numpy as np

root = Path(sys.argv[1]).resolve().parent
s = json.loads(Path(sys.argv[1]).read_text())
f = json.loads((root/'frames.json').read_text())[0]
v = np.memmap(root/s.get('vertices', 'vertices.bin'), dtype='<f4', mode='r').reshape(-1, 8)[:, :3]
ix = np.memmap(root/s.get('indices', 'indices.bin'), dtype='<u4', mode='r')
a, b, c = (np.array(f[k], float) for k in ('right', 'up', 'forward'))
a /= a@a
b /= b@b
planes = np.stack([c+a, c-a, c+b, c-b, c], axis=1)
mins = np.array([0, 0, 0, 0, .02])
stats = np.zeros((len(s['materials']), 8))
for d in s['draws']:
    for start in range(d['first'], d['first']+d['count'], 3*65536):
        end = min(start+3*65536, d['first']+d['count'])
        p = v[ix[start:end]]+np.array(f['offsets'][d['object']])-f['eye']
        counts = []
        for k in (1024, 128, 32, 1):
            q = np.arange(0, len(p), 3*k)
            lo = np.minimum.reduceat(p, q)
            hi = np.maximum.reduceat(p, q)
            visible = ((hi+lo)@planes+(hi-lo)@abs(planes) >= 2*mins).all(axis=1)
            counts.append(np.diff(np.r_[q, len(p)])[visible].sum()/3)
        # Omit triangles crossing the frustum boundary. The resulting area
        # gives a lower bound on geometric overlap before alpha and depth.
        inside = (p@planes >= mins).reshape(-1, 15).all(axis=1)
        p = p.reshape(-1, 3, 3)[inside].reshape(-1, 3)
        z = p@c
        x = (p@a/z*1920).reshape(-1, 3)
        y = (p@b/z*1080).reshape(-1, 3)
        area = .5*abs((x[:, 1]-x[:, 0])*(y[:, 2]-y[:, 0])-(y[:, 1]-y[:, 0])*(x[:, 2]-x[:, 0]))
        empty = (np.ceil(x.min(1)-.52) > x.max(1)-.48) | (np.ceil(y.min(1)-.52) > y.max(1)-.48)
        stats[d['material']] += counts+[len(area), (area < .25).sum(), area.sum(), empty.sum()]
print('material  frustum1024  frustum128  frustum32  frustum1  inside  belowQuarter  areaPx  emptyBox')
for i, row in enumerate(stats):
    print(i, *row.astype(int))
print('all', *stats.sum(axis=0).astype(int))
