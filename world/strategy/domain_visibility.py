"""Independent geometric crop selection. Run with Blender's Python."""
import sys,json,math,numpy as np
from pathlib import Path
from mathutils import Vector as V
from mathutils.bvhtree import BVHTree
d=Path(sys.argv[-1])
s=json.loads((d/'scene.json').read_text())
frames=json.loads((d/'frames.json').read_text())
v=np.fromfile(d/'vertices.bin','<f4').reshape(-1,8)[:,:3]
ix=np.fromfile(d/'indices.bin','<u4')
# Draw vertices need not be disjoint. Compact independently per draw.
for t in (0,6):
 f=frames[t]
 points=[];tri=[];owners=[]
 for j,b in enumerate(s['draws']):
    ids,ind=np.unique(ix[b['first']:b['first']+b['count']],return_inverse=True)
    tri.extend((ind.reshape(-1,3)+len(points)).tolist())
    points.extend((v[ids]+f['offsets'][b['object']]).tolist())
    owners.extend([j]*(len(ind)//3))
 tree=BVHTree.FromPolygons(points,tri,all_triangles=True)
 del points,tri
 L=V(f['light']);r=f['lights'][0]['radius'];eye=V(f['eye'])
 score=np.zeros((9,16,5),int)
 sites=64
 for y in range(20,2160,40):
  for x in range(20,3840,40):
    w=V(f['forward'])+(x/1920-1)*V(f['right'])+(1-y/1080)*V(f['up'])
    p,n,h,_=tree.ray_cast(eye,w)
    if p is None:continue
    if n.dot(w)>0:n=-n
    p+=.0003*n
    D=L-p;k=D.normalized();X=k.orthogonal().normalized();Y=k.cross(X)
    if D.dot(n)<=r or D.length<=r:continue
    cap=1-math.sqrt(1-(r/D.length)**2)
    clear=over=0
    for j in range(sites):
        q=cap*(j+.5)/sites;phi=j*2.39996322973
        w=(1-q)*k+math.sqrt(q*(2-q))*(math.cos(phi)*X+math.sin(phi)*Y)
        dist=D.length*(1-q)-math.sqrt(max(0,r*r-D.length_squared*q*(2-q)))
        hit,_,a,_=tree.ray_cast(p,w,dist)
        if hit is None:clear+=1;continue
        # Second intersection on another authored draw along the same segment.
        for z in range(6):
            hit+=.0002*w;left=dist-(hit-p).length
            if left<=0:break
            hit,_,b,_=tree.ray_cast(hit,w,left)
            if hit is None:break
            if owners[a]!=owners[b]:over+=1;break
    partial=0<clear<sites
    score[y//240,x//240]+=[1,partial,partial and over>0,0<clear<=4,0<clear<=4 and over>0]
 weight=score@[0,1,2,2,4]
 y,x=np.unravel_index(weight.argmax(),weight.shape)
 print('pose',t,'full',score.sum(axis=(0,1)),'top xy',240*x,240*y,score[y,x],flush=True)
 if t==0:chosen=(y,x)
 print('chosen',score[chosen],flush=True)
