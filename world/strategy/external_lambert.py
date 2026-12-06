"""Independent pinhole/direct Lambert spot integral. Run via external_ray.py in Blender.
No Cycles or World shading, aperture, camera or traversal code.
"""
import json,sys,math
import numpy as np
from pathlib import Path
from mathutils import Vector as V
from mathutils.bvhtree import BVHTree
d=Path(sys.argv[-2])
queries=json.loads(sys.argv[-1])
s=json.loads((d/'scene.json').read_text())
frames=json.loads((d/'frames.json').read_text())
v=np.fromfile(d/s['vertices'],'<f4').reshape(-1,8)[:,:3]
ix=np.fromfile(d/s['indices'],'<u4')
def geometry(f):
    points=[];tri=[]
    for b in s['draws']:
        m=s['materials'][b['material']]
        assert m['cutoff']<0 and m['base'][:3]==[.7]*3 and m['texture'] is None
        ids,ind=np.unique(ix[b['first']:b['first']+b['count']],return_inverse=True)
        tri.extend((ind.reshape(-1,3)+len(points)).tolist())
        points.extend((v[ids]+f['offsets'][b['object']]).tolist())
    return BVHTree.FromPolygons(points,tri,all_triangles=True)
def direct(f,tree,x,y,rng,offset,N=8192,mixed=None):
    eye=V(f['eye'])
    eye_ray=V(f['forward'])+((x+.5)/1920-1)*V(f['right'])+(1-(y+.5)/1080)*V(f['up'])
    p,n,_,_=tree.ray_cast(eye,eye_ray)
    rgb=np.zeros(3)
    if p is None:return rgb
    if n.dot(eye_ray)>0:n=-n
    origin=p+offset*n
    for l in f['lights']:
        delta=np.array(V(l['position'])-p)
        r=l['radius'];dist=np.linalg.norm(delta)
        inside=dist<=r
        cap=2 if inside else 1-math.sqrt(1-(r/dist)**2)
        a=delta/dist if dist else np.array([0,0,1])
        b=np.cross(a,np.eye(3)[np.argmin(abs(a))]);b/=np.linalg.norm(b)
        c=np.cross(a,b)
        u=1-cap*(np.arange(N)+rng.random(N))/N
        phi=rng.random(N)*2*math.pi
        w=u[:,None]*a+np.sqrt(1-u*u)[:,None]*(np.cos(phi)[:,None]*b+np.sin(phi)[:,None]*c)
        t=dist*u+(1 if inside else -1)*np.sqrt(np.maximum(0,r*r-dist*dist*(1-u*u)))
        seg=t[:,None]*w-offset*np.array(n)
        cosine=(w*np.array(n)).sum(1)
        assert np.isfinite(cosine).all() and np.isfinite(seg).all()
        active=np.flatnonzero(cosine>0)
        visible=[cosine[j] for j in active
                 if tree.ray_cast(origin,V(seg[j]),max(0,V(seg[j]).length-offset))[0] is None]
        if mixed is not None and 0<len(visible)<len(active):mixed.append(True)
        value=sum(visible)
        rgb+=np.array(l['power'])*2*cap/(math.pi*r*r)*value/N
    return rgb*.7*np.array(f['tint'])
if '--grid' in sys.argv:
    for i in (2,3):
        f=frames[i];tree=geometry(f)
        rng=[np.random.default_rng(7300+2*i+j) for j in range(2)]
        for y in range(60,2160,120):
            for x in range(60,3840,120):
                mixed=[]
                a=[direct(f,tree,x,y,r,1e-5,2048,mixed).tolist() for r in rng]
                print('grid',json.dumps([i,x,y,bool(mixed),a]))
    # Return normally so Blender has a chance to flush all output.
    queries=[]
for i in ((0,1) if queries else ()):
    f=frames[i];tree=geometry(f)
    for pose,x,y in queries:
        if i==pose:
            vals=[direct(f,tree,x,y,np.random.default_rng(109+j),eps).tolist()
                  for eps,j in ((1e-5,0),(1e-5,1),(.0003,0))]
            print('spot',json.dumps([pose,x,y,vals]),flush=True)
            if '--footprint' in sys.argv:
                # Postselected sensitivity. Continuous Gaussian corresponding
                # to Cycles width .01 before tabulation, then a full pixel.
                for width in (.0025,.5):
                    for seed in (315,316):
                        rng=np.random.default_rng(seed)
                        jitter=rng.normal(0,width,(512,2)) if width<.5 else rng.uniform(-.5,.5,(512,2))
                        result=np.mean([direct(f,tree,x+float(u),y+float(v),rng,1e-5,128) for u,v in jitter],axis=0)
                        print('foot',json.dumps([pose,x,y,width,seed,result.tolist()]),flush=True)
