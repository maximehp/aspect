"""Independent CPU optical spot checks. Run inside Blender from fair.py."""
import json,sys
from pathlib import Path
import numpy as np
from mathutils import Vector
from mathutils.bvhtree import BVHTree

def tree(d,s,f):
    v=np.fromfile(d/s['vertices'],'<f4').reshape(-1,8)[:,:3]
    ix=np.fromfile(d/s['indices'],'<u4')
    points=[];faces=[]
    for draw in s['draws']:
        assert s['materials'][draw['material']]['cutoff']<0
        ids,local=np.unique(ix[draw['first']:draw['first']+draw['count']],return_inverse=True)
        faces.extend((len(points)+local.reshape(-1,3)).tolist())
        points.extend((v[ids]+f['offsets'][draw['object']]).tolist())
    return BVHTree.FromPolygons(points,faces,all_triangles=True)

def sample(b,f,data,lamp,seed,small):
    n=32768
    N,V,base,f0=data[4:7],data[8:11],data[16:19],data[20:23]
    N=N/np.linalg.norm(N);V=V/np.linalg.norm(V)
    p=data[36:39]-.0003*N
    origin=p+(.00001 if small else .0003)*N
    L=f['lights'][lamp]
    d=np.asarray(L['position'])-p
    r=L['radius'];dist=np.linalg.norm(d)
    k=d/dist
    u=np.cross(k,np.eye(3)[np.argmin(abs(k))]);u/=np.linalg.norm(u)
    v=np.cross(k,u)
    cap=1-np.sqrt(1-(r/dist)**2)
    rng=np.random.default_rng(seed)
    q=(np.arange(n)+rng.random(n))*cap/n
    phi=2*np.pi*rng.random(n)
    z=1-q;s=np.sqrt(q*(2-q))
    w=z[:,None]*k+s[:,None]*(np.cos(phi)[:,None]*u+np.sin(phi)[:,None]*v)
    t=dist*z-np.sqrt(np.maximum(0,r*r-dist*dist*s*s))
    endpoint=p+t[:,None]*w
    seg=endpoint-origin;l=np.linalg.norm(seg,axis=1)
    dirs=seg/l[:,None]
    first,last=(.00001,.00001) if small else (.0002,.0004)
    admitted=[j for j in range(n) if b.ray_cast(Vector(origin+first*dirs[j]),Vector(dirs[j]),float(l[j]-first-last))[0] is None]
    h=w[admitted]+V;h/=np.linalg.norm(h,axis=1)[:,None]
    nl=np.clip((w[admitted]*N).sum(1),0,1);nh=np.clip((h*N).sum(1),0,1);vh=np.clip((h*V).sum(1),0,1)
    aa=data[46];nv=max(.001,N@V);gv=np.sqrt(nv*nv*(1-aa)+aa)
    D=aa/np.maximum(1e-12,(nh*nh*(aa-1)+1)**2)
    G=.5/np.maximum(1e-7,nl*gv+nv*np.sqrt(nl*nl*(1-aa)+aa))
    F=f0+(1-f0)*(1-vh[:,None])**5
    value=(nl[:,None]*((1-F)*base+(D*G)[:,None]*F)).sum(0)/n
    return (value*np.asarray(L['power'])*(2*cap/(np.pi*r*r))).tolist()

d=Path(sys.argv[-1])
s=json.loads((d/'scene.json').read_text());fs=json.loads((d/'frames.json').read_text())
jobs=json.loads((d.parent/'checks.json').read_text())
for i in sorted({job[1] for job in jobs}):
    b=tree(d,s,fs[i])
    for key,pose,row,lamp in jobs:
        if pose==i:
            print('spot',json.dumps([key,*[sample(b,fs[i],np.array(row),lamp,j,t) for t,j in [(False,5197),(False,5189),(True,5197),(True,5189)]]]),flush=True)
    witness=d.parent/'witness.json'
    if witness.exists():
        counts={}
        for mode,label,pose,origin,segments in json.loads(witness.read_text()):
            if pose!=i:continue
            c=counts.setdefault((mode,label),[0,0,0]);c[0]+=1;c[1]+=bool(segments)
            for seg in segments:
                w=Vector(seg);dist=w.length;w.normalize()
                if b.ray_cast(Vector(origin)+.0002*w,w,dist-.0006)[0] is None:
                    c[2]+=1;break
        for key,value in counts.items():print('witness',i,*key,*value,flush=True)
    del b
