"""CPU feasibility only. Run with factory Blender as for town_support.py."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
sys.dont_write_bytecode=True
from town_support import Vector, f, np, tree, owner

def contacts(X,Y,phase,N=32768):
    ray=Vector(f['forward'])+float(X/1920-1)*Vector(f['right'])+float(1-Y/1080)*Vector(f['up'])
    a,n,j,_=tree.ray_cast(Vector(f['eye']),ray)
    if n.dot(ray)>0:n=-n
    rot=Vector((0,0,1)).rotation_difference(n)
    k=np.arange(N)
    r=np.sqrt((k+.5)/N)
    az=k*np.pi*(3-np.sqrt(5))+phase
    w=np.zeros((128,128))
    for xyz in zip(r*np.cos(az),r*np.sin(az),np.sqrt(1-r*r)):
        z,_,i,_=tree.ray_cast(a+.0003*n,rot@Vector(xyz))
        if i is None or owner[i]!=2 or abs(z.y)>.001:continue
        x,y=int(np.floor((z.x+24)*4)),int(np.floor((z.z+88)*4))
        if 0<=x<128 and 0<=y<128:w[x,y]+=1/N
    return w

def atoms(mode):
    if mode!='filter':return np.eye(4)
    # Hardware bilinear in eighth-texel steps, normalized to unit Euclidean norm.
    g=np.arange(9)/8
    u=np.stack([1-g,g],1)
    q=np.einsum('ij,kl->ikjl',u,u).reshape(-1,4)
    return q/np.linalg.norm(q,axis=1,keepdims=True)

def fit(w,mode):
    # Best single positive least squares update among these taps. No backtracking.
    a=atoms(mode)
    residual=w.copy()
    for count in range(1,17):
        m=residual
        best=0
        for level in range(1 if mode=='fine' else 7):
            blocks=np.lib.stride_tricks.sliding_window_view(m,(2,2)).reshape(-1,4)
            cand=np.flatnonzero(blocks.max(1)>0)
            if len(cand):
                dot=np.einsum('ij,kj->ik',blocks[cand],a)
                assert np.isfinite(dot).all()
                if dot.max()>best:
                    best=dot.max()
                    b,j=np.unravel_index(dot.argmax(),dot.shape)
                    x,y=divmod(int(cand[b]),len(m)-1)
                    scale=2**level
                    value=best*a[j].reshape(2,2)/scale
            m=m.reshape(len(m)//2,2,len(m)//2,2).sum((1,3))/2
        if best>0:
            residual[x*scale:(x+2)*scale,y*scale:(y+2)*scale]-=value.repeat(scale,0).repeat(scale,1)
        if count in (1,2,4,16):yield w-residual

def error(w,p):
    # Supremum scalar error over independently varying donor values in [0,1].
    e=w-p
    return max(np.maximum(e,0).sum(),np.maximum(-e,0).sum())

rows=[]
for y in range(1695,1800,30):
    for x in range(2775,2880,30):
        w=contacts(x,y,0)
        v=contacts(x,y,1.123)
        rows.append((w,v))
mass=sum(v.sum() for w,v in rows)
print('rows with support, mean held mass, split sensitivity',
      sum(v.any() for w,v in rows),mass/len(rows),sum(error(w,v) for w,v in rows)/mass)
for mode in ['fine','box','filter']:
    fits=[list(fit(w,mode)) for w,v in rows]
    for j,kind in enumerate(['training','held']):
        for normalize in (False,True):
            def prediction(p,w):
                return p*(w.sum()/p.sum()) if normalize and p.sum()>0 else p
            e=np.sum([[error(t[j],prediction(p,t[0])) for p in candidates]
                      for t,candidates in zip(rows,fits)],axis=0)
            print(mode,kind,'mass correction',normalize,e/sum(t[j].sum() for t in rows))
