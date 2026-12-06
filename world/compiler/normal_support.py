"""Screen whole-draw normal sparsity and one-sided light rejection on translated packets."""
from pathlib import Path
import json
import sys
import numpy as np


def sign(lo, hi, nlo, nhi, x):
    # A conservative real-arithmetic interval. This census uses doubles,
    # no production rejection is taken from near-zero signs.
    p = np.stack((x-hi,x-lo))
    q = np.stack((nlo,nhi))
    span = p[:,None]*q[None,:]
    return int(span.min((0,1)).sum()>1e-6)-int(span.max((0,1)).sum()<-1e-6)


def screen(root):
    scene=json.loads((root/'scene.json').read_text())
    poses=json.loads((root/'frames.json').read_text())[:64]
    v=np.fromfile(root/scene['vertices'],'<f4').reshape(-1,8)
    ids=np.fromfile(root/scene['indices'],'<u4')
    total=draws=lights=skip=taps=tri_taps=0
    for b in scene['draws']:
        m=scene['materials'][b['material']]
        if m['metallic'] or m['cutoff']>=0 or any(m.get(k) for k in ('normal','mrTexture','emissiveTexture','transmission')):
            continue
        x=v[ids[b['first']:][:b['count']],:6].astype(float)
        lo,hi=x.min(0),x.max(0)
        draws+=1
        total+=len(x)//3
        taps+=np.count_nonzero((lo[3:]==0)&(hi[3:]==0))*(len(x)//3)
        tri_taps+=np.count_nonzero((x[:,3:].reshape(-1,3,3)==0).all(1))
        for f in poses:
            offset=np.array(f['offsets'][b['object']])
            def side(p):
                return sign(lo[:3],hi[:3],lo[3:],hi[3:],np.array(p)-offset)
            eye=side(f['eye'])
            for p in (f['light'],f['light2']):
                lights+=1
                skip+=int(eye*side(p)<0)
    print(root.name,dict(draws=draws,triangles=total,all_taps=3*total,
          draw_zero_taps=taps,triangle_zero_taps=tri_taps,draw_light_pairs=lights,opposite_side=skip))


for name in sys.argv[1:]:
    screen(Path(name))
