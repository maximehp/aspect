import json, hashlib, math
from pathlib import Path
import numpy as np

def digest(b): return hashlib.sha256(b).hexdigest()
def save(p,x): p.write_text(json.dumps(x,allow_nan=False,indent=2)+'\n')
def unit(x):
    d=np.linalg.norm(x,axis=-1,keepdims=True)
    if np.any(d<1e-12): raise ValueError('zero vector')
    return x/d

def motion(eye,f,h,scale,groups):
    f=unit(f); r=unit(np.cross(f,[0,1,0])); u=np.cross(r,f)
    out=[]
    for i in range(1024):
        s=math.sin
        jump=(32<=i<48) or (i>=64 and (i//64)%2==1)
        j=float(jump)
        e=eye+scale*(r*(.10*s(.031*i)+.38*j)+u*.046*s(.043*i)+f*(.10+.08*s(.025*i)+.22*j))
        a=unit(f+r*(.056*s(.036*i)-.16*j)+u*.034*s(.029*i))
        b=unit(np.cross(a,[0,1,0])); c=np.cross(b,a)
        l=eye+scale*(f*(1.5+.16*s(.037*i))+u*(.52+.09*s(.051*i))+r*(.4*s(.057*i)-.45*j))
        k=eye+scale*(f*(2.7+.20*s(.033*i))+u*.34+r*(-.65+.22*s(.048*i)+.6*j))
        out.append(dict(eye=e.tolist(),forward=a.tolist(),right=(b*h).tolist(),up=(c*h*9/16).tolist(),
            light=l.tolist(),light2=k.tolist(),power=(scale**2*np.array([10+2*s(.042*i),8,6])).tolist(),
            power2=(scale**2*np.array([4,6,9+2*s(.061*i)])).tolist(),ambient=[.14,.16,.20],
            tint=[.88+.10*s(.073*i),.90+.08*s(.039*i+.5),.91-.08*s(.021*i)],
            offsets=[[0,0,0]]+[(scale*(r*(.045*s((.036+.009*g)*i+g)+(-1)**g*.21*j)+f*.022*s(.04*i+2*g))).tolist() for g in range(groups)]))
    return out

class World:
    def __init__(self,path):
        self.path=Path(path); self.path.mkdir()
        self.v=[]; self.i=[]; self.draws=[]; self.materials=[]; self.n=self.m=0
    def add(self,p,n,uv,idx,T,mat,obj,**extra):
        if not np.allclose(T[3],[0,0,0,1]): raise ValueError('non-affine')
        A=T[:3,:3]; idx=np.asarray(idx).reshape(-1,3)
        if idx.min()<0 or idx.max()>=len(p): raise ValueError('index out of bounds')
        if np.linalg.det(A)<0: idx=idx[:,[0,2,1]]
        v=np.column_stack((p@A.T+T[:3,3],unit(n@np.linalg.inv(A)),uv)).astype('<f4')
        if not np.isfinite(v).all() or v.shape[1]!=8 or self.n+len(v)>2**32: raise ValueError('invalid vertex data')
        self.v.append(v); self.i.append((idx.astype(np.int64)+self.n).astype('<u4'))
        self.draws.append(dict(first=self.m,count=int(idx.size),material=mat,object=obj,**extra))
        self.n+=len(v); self.m+=idx.size
    def finish(self,frames,**extra):
        p=self.path; v=np.concatenate(self.v); i=np.concatenate(self.i)
        v.tofile(p/'vertices.bin'); i.tofile(p/'indices.bin')
        save(p/'scene.json',dict(vertices='vertices.bin',indices='indices.bin',draws=self.draws,materials=self.materials))
        save(p/'frames.json',frames)
        save(p/'audit.json',dict(vertices=len(v),triangles=len(i),draws=len(self.draws),materials=len(self.materials),
            bounds=[v[:,:3].min(0).tolist(),v[:,:3].max(0).tolist()],movingGroups=len(frames[0]['offsets'])-1,
            movingTriangles=sum(d['count']//3 for d in self.draws if d['object']),**extra))
        (p/'SHA256SUMS').write_text(''.join(digest(f.read_bytes())+'  '+f.name+'\n' for f in sorted(p.iterdir()) if f.name!='SHA256SUMS'))
