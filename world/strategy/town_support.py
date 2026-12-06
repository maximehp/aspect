"""Sample geometric first hits and survivor eligibility on the public Town packet.
Run inside factory Blender with --python-exit-code 1. No shading or timing."""
import json, math
from pathlib import Path
import numpy as np
from mathutils import Vector
from mathutils.bvhtree import BVHTree

p=Path(__file__).resolve().parents[2]/'benchmarks/aspect-world/assets/town_view'
s=json.loads((p/'scene.json').read_text())
frames=json.loads((p/'frames.json').read_text())[:64]
f=frames[31]
d=s['draws']
v=np.fromfile(p/'vertices.bin','<f4').reshape(-1,8)[:,:3]
ix=np.fromfile(p/'indices.bin','<u4')
offset=np.asarray([g['offsets'] for g in frames])
moving=np.ptp(offset,axis=0).any(1)
verts,faces,owner,boxes=[],[],[],[]
for j,q in enumerate(d):
    k=q['object']
    ids,inv=np.unique(ix[q['first']:q['first']+q['count']],return_inverse=True)
    a=v[ids]
    faces.extend(inv.reshape(-1,3)+len(verts))
    verts.extend(a+offset[31,k])
    owner.extend([j]*(len(inv)//3))
    if moving[k]:
        boxes.append([a.min(0)+offset[:,k].min(0),a.max(0)+offset[:,k].max(0)])
b=np.asarray(boxes)
tree=BVHTree.FromPolygons(verts,faces,all_triangles=True)
def fixed(j):
    return not moving[d[owner[j]]['object']]
def sample(x,y,w,h,nx,ny,N):
    counts=np.zeros(8,dtype=int)
    k=np.arange(N)
    r=np.sqrt((k+.5)/N)
    az=k*math.pi*(3-math.sqrt(5))
    local=[Vector((i,j,l)) for i,j,l in zip(r*np.cos(az),r*np.sin(az),np.sqrt(1-r*r))]
    for Y in y+(np.arange(ny)+.5)*h/ny:
        for X in x+(np.arange(nx)+.5)*w/nx:
            ray=Vector(f['forward'])+float(X/1920-1)*Vector(f['right'])+float(1-Y/1080)*Vector(f['up'])
            a,n,j,_=tree.ray_cast(Vector(f['eye']),ray)
            if j is None:continue
            counts[0]+=1
            if not fixed(j):continue
            counts[1]+=1
            if n.dot(ray)>0:n=-n
            q=Vector((0,0,1)).rotation_difference(n)
            for t in local:
                z,_,i,_=tree.ray_cast(a+.0003*n,q@t)
                if i is None:continue
                counts[2]+=1
                if not fixed(i):continue
                counts[3]+=1
                grass=s['materials'][d[owner[i]]['material']]['name']=='GrassMaterial'
                counts[4]+=grass
                # Deliberately loose box enclosing segment and endpoints expanded
                # by 0.5 scene units on each axis. Only tests movers, not other
                # geometry, shading normals, visibility over that footprint or radiance.
                lo=np.minimum(a,z)-.5
                hi=np.maximum(a,z)+.5
                if ((b[:,0]<=hi)&(b[:,1]>=lo)).all(1).any():continue
                counts[5]+=1
                counts[6]+=grass
                counts[7]+=owner[i]==2
    print(nx*ny,N,'camera fixedCamera hit fixedPair grass safe safeGrass safeFloor',counts)

if __name__=="__main__":
    sample(2760,1680,120,120,8,8,512)
    sample(0,0,3840,2160,64,36,128)
