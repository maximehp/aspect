"""Conservative camera clearance over the generated trail, including translated plants."""
import argparse, json
from pathlib import Path
import numpy as np

def check(scene,radius):
    packet=json.loads((scene/'scene.json').read_text())
    frames=json.loads((scene/'frames.json').read_text())
    eye=np.array([f['eye'] for f in frames])
    offsets=np.array([f['offsets'] for f in frames])
    v=np.memmap(scene/packet['vertices'],'<f4','r').reshape(-1,8)
    ix=np.memmap(scene/packet['indices'],'<u4','r')
    affected=set()
    suspect=0
    for d in packet['draws']:
        # Work in each translated group's local frame. Inflate the swept centre
        # box for a camera cube and a small float conversion margin.
        a=eye-offsets[:,d['object']]
        b=np.roll(a,-1,axis=0)
        lo=np.minimum(a,b)-radius-1e-5
        hi=np.maximum(a,b)+radius+1e-5
        for start in range(d['first'],d['first']+d['count'],3072):
            ids=ix[start:min(start+3072,d['first']+d['count'])]
            tri=v[ids,:3].reshape(-1,3,3)
            mn,mx=tri.min(axis=1),tri.max(axis=1)
            rows=np.flatnonzero(np.all((lo<=mx.max(axis=0))&(hi>=mn.min(axis=0)),axis=1))
            for i in rows:
                n=int(np.all((lo[i]<=mx)&(hi[i]>=mn),axis=1).sum())
                if n:
                    affected.add(int(i))
                    suspect+=n
    return dict(poses=len(frames),half_extent_m=radius,possible_triangle_intervals=suspect,
                possible_segments=sorted(affected))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('scene',type=Path)
    ap.add_argument('--radius',type=float,default=.1)
    a=ap.parse_args()
    print(json.dumps(check(a.scene,a.radius),indent=1))
