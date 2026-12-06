"""Disposable two-level optical chart screen. See HIERARCHY.md."""
from pathlib import Path
import argparse,json,shutil,time
import numpy as np
from PIL import Image
def roots(t,n):
    # Connected topology only. Never merge independent sheets or material draws.
    parent=np.arange(n,dtype=np.int32)
    while True:
        ids=parent[t]
        lo=ids.min(1)
        if (ids==lo[:,None]).all():return parent
        for k in range(3):np.minimum.at(parent,ids[:,k],lo)
        while (parent[parent]!=parent).any():parent=parent[parent]

def bounds(c,p,n):
    lo=np.full((n,p.shape[1]),np.inf,'f4')
    hi=-lo
    np.minimum.at(lo,c,p);np.maximum.at(hi,c,p)
    return lo,hi

def moment(p,t,c,n,alpha,cut,lo,hi):
    # Six one-sided axis projections, transmitted area removed before accumulation.
    # Also charge normal response and first position moments of occupied support.
    q=p[t]
    g=np.cross(q[:,1,:3]-q[:,0,:3],q[:,2,:3]-q[:,0,:3])
    if alpha is not None:
        cov=0
        uv=q[:,:,6:8]
        for k in range(3):
            v=(uv.sum(1)+3*uv[:,k])/6
            x,y=((v%1)*alpha.shape[::-1]).astype(int).T
            cov=cov+(alpha[y%len(alpha),x%alpha.shape[1]]>=cut)/3
        g*=cov[:,None]
    total=np.linalg.norm(g,axis=1)
    centre=(lo+hi)*.5
    span=np.maximum((hi-lo).max(1),1e-10)
    offset=(q[:,:,:3].mean(1)-centre[c])/span[c,None]
    full=np.c_[total[:,None]*offset,np.maximum(g,0),np.maximum(-g,0),total[:,None]*q[:,:,3:6].mean(1),total]
    return np.stack([np.bincount(c,u,minlength=n) for u in full.T],1)
def simplify(v,t,alpha,cut,bins,tol,views,pixels):
    comp=roots(t,len(v))
    _,c=np.unique(comp,return_inverse=True);n=c.max()+1
    ct=c[t[:,0]]
    count=np.bincount(ct,minlength=n)
    lo,hi=bounds(c,v[:,:3],n)
    rad=(hi-lo).max(1)
    active=(count>=8)&(count<=512)&(rad>0)
    if not active.any():return t,0
    key=c.astype('i8')
    size=np.maximum(rad[c,None],1e-20)
    for a in np.floor((v[:,:3]-lo[c])*bins/size+.5).astype(int).T:
        key=key*(bins+2)+a
    # Retain a real extreme so thin islands can survive. No averaged UV.
    r=((v[:,:3]-(lo[c]+hi[c])*.5)**2).sum(1)
    order=np.argsort(-r,kind='stable')
    _,i,inv=np.unique(key[order],return_index=True,return_inverse=True)
    remap=order.copy()
    remap[order]=order[i][inv]
    q=remap[t]
    ok=(q[:,0]!=q[:,1])&(q[:,1]!=q[:,2])&(q[:,2]!=q[:,0])
    a=moment(v,t,ct,n,alpha,cut,lo,hi)
    b=moment(v,q[ok],ct[ok],n,alpha,cut,lo,hi)
    err=np.linalg.norm(a-b,axis=1)/np.maximum(a[:,-1],1e-20)
    accept=active&(a[:,-1]>0)&(b[:,-1]>0)&(err<=tol)
    if pixels:
        # Preserve every chart whose displacement budget fails for any sampled
        # observer or any placement. Camera-equivalent angular screen only.
        # This is not a visibility bound or a guarantee between sampled poses.
        delta=np.zeros(n)
        np.maximum.at(delta,c,np.linalg.norm(v[:,:3]-v[remap,:3],axis=1))
        for low,high,focal in views:
            dist=np.linalg.norm(np.maximum(0,np.maximum(lo-high,low-hi)),axis=1)
            accept&=delta*focal<=pixels*dist
    keep=~accept[ct]|ok
    out=np.where(accept[ct,None],q,t)[keep]
    return out,int(accept.sum())

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scene',type=Path);p.add_argument('dest',type=Path)
    p.add_argument('--bins',type=int,default=5);p.add_argument('--tol',type=float,default=.35)
    p.add_argument('--pixels',type=float,default=0,help='optional approximate camera and light displacement cap on the packet walk')
    a=p.parse_args()
    src=a.scene.resolve();dst=a.dest.resolve();dst.mkdir()
    start=time.perf_counter()
    s=json.loads((src/'scene.json').read_text())
    v=np.memmap(src/s.get('vertices','vertices.bin'),dtype='<f4',mode='r').reshape(-1,8)
    ix=np.memmap(src/s.get('indices','indices.bin'),dtype='<u4',mode='r')
    old={};alp={};verts=0;before=after=unique=0
    views={}
    if a.pixels:
        frames=json.loads((src/'frames.json').read_text())
        focal=max(1920/np.linalg.norm(f['right']) for f in frames)
        for d in s['draws']:
            key=d['first'],d['count'],d['material']
            mat=np.asarray(d.get('affine',np.eye(4)[:3]))
            inv=np.linalg.inv(mat[:,:3])
            offset=np.array([f['offsets'][d['object']] for f in frames])
            if not all(f.get('lights') for f in frames):raise ValueError('explicit lights required')
            for k in range(-1,max(len(f['lights']) for f in frames)):
                pos=np.array([(f['eye'] if k<0 else f['lights'][k]['position'])-off for f,off in zip(frames,offset) if k<len(f['lights'])])
                pts=(pos-mat[:,3])@inv.T
                views.setdefault(key,[]).append((pts.min(0),pts.max(0),focal*np.linalg.cond(mat[:,:3])))
    with (dst/'vertices.bin').open('wb') as vv,(dst/'indices.bin').open('wb') as ii:
        for d in s['draws']:
            key=d['first'],d['count'],d['material']
            before+=d['count']//3
            if key not in old:
                f,k,m=key
                ids,inv=np.unique(ix[f:f+k],return_inverse=True)
                mat=s['materials'][m];cut=mat.get('cutoff',-1)
                if m not in alp:
                    alp[m]=np.asarray(Image.open(src/mat['texture']).convert('RGBA'))[:,:,3]*(mat['base'][3]/255) if cut>=0 and mat.get('texture') else None
                q,n=simplify(v[ids],inv.reshape(-1,3),alp[m],cut,a.bins,a.tol,views.get(key),a.pixels)
                used,compact=np.unique(q.reshape(-1),return_inverse=True)
                old[key]=ii.tell()//4,q.size
                v[ids[used]].tofile(vv)
                (compact+verts).astype('<u4').tofile(ii);verts+=len(used);unique+=len(q)
                if k>100000:print(m,k//3,len(q),n,flush=True)
            d['first'],d['count']=old[key];after+=d['count']//3
    s.update(vertices='vertices.bin',indices='indices.bin')
    (dst/'scene.json').write_text(json.dumps(s))
    for m in s['materials']:
        for k in ['texture','normal','mrTexture','emissiveTexture']:
            if m.get(k):
                name=Path(m[k])
                if name.is_absolute() or '..' in name.parts:raise ValueError('relative packet textures required')
                if not (dst/name).exists():
                    (dst/name).parent.mkdir(parents=True,exist_ok=True)
                    shutil.copyfile(src/name,dst/name)
    shutil.copyfile(src/'frames.json',dst/'frames.json')
    print('triangles',before,after,'unique after',unique,'vertices',verts,'seconds',time.perf_counter()-start)
if __name__=='__main__':main()
