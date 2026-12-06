"""Analytic, moving two-aperture check. Emit an ordinary World fixture."""
import json,struct,sys
from pathlib import Path
p=Path(sys.argv[1]);p.mkdir()
v=[];ix=[];draws=[]
for z in [2,2.2,4]:
    first=len(ix);o=len(v)
    for y in [-1,-.5,.5,1]:
        for x in [-1,-.004,.004,1]:
            v.append([x,y,z,0,0,-1,x,y])
    for y in range(3):
        for x in range(3):
            if z<4 and x==y==1:continue
            j=o+y*4+x
            ix.extend([j,j+4,j+1,j+1,j+4,j+5])
    draws.append(dict(first=first,count=len(ix)-first,material=int(z==4),object=len(draws)))
(p/'vertices.bin').write_bytes(b''.join(struct.pack('<8f',*u) for u in v))
(p/'indices.bin').write_bytes(struct.pack('<%dI'%len(ix),*ix))
m=[dict(base=[k,k,k,1],metallic=0,roughness=1,cutoff=-1) for k in [0,1]]
(p/'scene.json').write_text(json.dumps(dict(draws=draws,materials=m)))
frames=[]
for z,x in [(3,0),(3,.012),(3,0),(1.9,0)]:
    frames.append(dict(eye=[0,0,z],forward=[0,0,1],right=[1,0,0],up=[0,9/16,0],
        ambient=[0,0,0],tint=[1,1,1],lights=[dict(position=[0,0,0],power=[10]*3)],
        offsets=[[0,0,0],[x,0,0],[0,0,0]]))
(p/'frames.json').write_text(json.dumps(frames))
