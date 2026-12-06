"""Offline eligibility screen. Unoccluded intercepted power, not visible light."""
from pathlib import Path
import json
import sys
import time
import numpy as np


def dot(x,y):
    return np.einsum('...k,...k->...',x,y)


def omega(a,b,c):
    # Inputs are unit directions in a common open hemisphere.
    return 2*np.arctan2(dot(a,np.cross(b,c)),1+dot(a,b)+dot(a,c)+dot(b,c))


def quadrature(p,n):
    # Integrate |normal . direction|/distance^2 in the original surface plane.
    # Duffy map (u,v) -> (u,(1-u)v) includes the barycentric area factor.
    a,b,c=p.transpose(1,0,2)
    e,f=b-a,c-a
    h=abs(dot(a,np.cross(e,f)))
    nodes,weights=np.polynomial.legendre.leggauss(n)
    total=0.
    for u,s in zip((nodes+1)/2,weights/2):
        for v,t in zip((nodes+1)/2,weights/2):
            q=a+u*e+(1-u)*v*f
            total+=s*t*(1-u)*h/(dot(q,q)**1.5)
    return total


def compile_draw(tri):
    # One incidence map, reusable while the mesh and material partition persist.
    p,t=np.unique(tri.reshape(-1,3),axis=0,return_inverse=True)
    t=t.reshape(-1,3)
    x=t.reshape(-1)
    y=np.roll(t,-1,axis=1).reshape(-1)
    pairs=np.stack([np.minimum(x,y),np.maximum(x,y)],axis=1)
    edge,ids=np.unique(pairs,axis=0,return_inverse=True)
    ids=ids.reshape(-1,3)
    signs=np.sign(y-x).reshape(-1,3)
    # Plane dot (1,-lamp) has the sign of the radial determinant.
    a,b,c=tri.transpose(1,0,2)
    n=np.cross(b-a,c-a)
    mag=np.linalg.norm(n,axis=1)
    n/=np.where(mag>0,mag,1)[:,None]
    planes=np.column_stack([dot(n,a),n])
    # Block nearby coefficient vectors, compile one signed boundary for
    # each. A sign-stable block need not inspect any constituent plane.
    span=np.ptp(planes,axis=0)
    code=np.rint((planes-planes.min(0))*4095/np.where(span>0,span,1)).astype(np.int64)
    # Interleave four coefficients. Codes only influence grouping.
    morton=np.zeros(len(t),dtype=np.int64)
    for bit in range(12):
        for k in range(4):
            morton|=((code[:,k]>>bit)&1)<<(4*bit+k)
    order=np.argsort(morton,kind='stable')
    start=np.arange(0,len(order),64)
    planes,ids,signs=planes[order],ids[order],signs[order]
    group=np.arange(len(order))//64
    lo=np.minimum.reduceat(planes,start,axis=0)
    hi=np.maximum.reduceat(planes,start,axis=0)
    key,back=np.unique(ids+group[:,None]*len(edge),return_inverse=True)
    net=np.bincount(back.reshape(-1),weights=signs.reshape(-1))
    used=net!=0
    return (p,t,edge,ids,signs,planes,lo,hi,key[used]//len(edge),
            key[used]%len(edge),net[used],p.min(0),p.max(0))


def evaluate(plan,lamp):
    p,t,edge,ids,signs,planes,lo,hi,block,boundary,net,pmin,pmax=plan
    margin=np.maximum(pmin-lamp,lamp-pmax)
    k=margin.argmax()
    if margin[k]<=1.e-6:
        return None
    axis=np.eye(3)[k]*np.sign(pmin[k]-lamp[k])
    arg=np.r_[1.,-lamp]
    lower=np.minimum(lo*arg,hi*arg).sum(1)
    upper=np.maximum(lo*arg,hi*arg).sum(1)
    orientation=(lower>1.e-10).astype(int)-(upper< -1.e-10)
    mixed=(np.flatnonzero(orientation==0)[:,None]*64+np.arange(64)).reshape(-1)
    mixed=mixed[mixed<len(t)]
    sign=np.sign(dot(planes[mixed],arg))
    key=np.r_[boundary,ids[mixed].reshape(-1)]
    weights=np.r_[net*orientation[block],(sign[:,None]*signs[mixed]).reshape(-1)]
    coeff=np.bincount(key,weights=weights)
    active=np.flatnonzero(coeff)
    q=p[edge[active]]-lamp
    u=q/np.linalg.norm(q,axis=2)[:,:,None]
    total=(coeff[active]*omega(axis,u[:,0],u[:,1])).sum()
    return total,len(active),len(mixed),len(lo)


def direct(plan,lamp):
    p,t=plan[:2]
    q=p-lamp
    u=q/np.linalg.norm(q,axis=1)[:,None]
    return abs(omega(*u[t].transpose(1,0,2)))


def screen(root):
    s=json.loads((root/'scene.json').read_text())
    poses=json.loads((root/'frames.json').read_text())
    v=np.fromfile(root/s['vertices'],'<f4').reshape(-1,8)
    ix=np.fromfile(root/s['indices'],'<u4')
    plans=[]
    start=time.perf_counter()
    for d in s['draws']:
        m=s['materials'][d['material']]
        # Only integrate spatially constant nonzero diffuse responses with
        # full opaque admission. Scalar tint remains a per-pose parameter.
        if (m['cutoff']>=0 or m['metallic']>=1 or m.get('transmission',0)>=1 or
                m.get('texture') or m.get('mrTexture')):
            continue
        rho=np.array(m['base'][:3])*(1-m['metallic'])*(1-m.get('transmission',0))
        if not np.any(rho):
            continue
        tri=v[ix[d['first']:][:d['count']],:3].reshape(-1,3,3).astype(float)
        plans.append((d['object'],rho,compile_draw(tri)))
    print("build seconds",time.perf_counter()-start)
    retained=sum(a.nbytes for _,_,plan in plans for a in plan)
    print(root.name,'all triangles',len(ix)//3,'constant draws',len(plans),
          'triangles',sum(len(q[1]) for _,_,q in plans),'numpy array bytes',retained)
    max_error=0.
    samples=[]
    cost=[]
    for i in (0,1,31,32):
        f=poses[i]
        for light,power in (('light','power'),('light2','power2')):
            angle=0.
            flux=np.zeros(3)
            needed=terms=mixed=blocks=0
            times=np.zeros(2)
            for obj,rho,plan in plans:
                p,t=plan[:2]
                lamp=np.asarray(f[light])-f['offsets'][obj]
                start=time.perf_counter()
                result=evaluate(plan,lamp)
                times[0]+=time.perf_counter()-start
                if result is None:
                    continue
                reduced,nedges,unresolved,groups=result
                start=time.perf_counter()
                individual=direct(plan,lamp)
                times[1]+=time.perf_counter()-start
                mixed+=unresolved
                blocks+=groups
                max_error=max(max_error,abs(reduced-individual.sum()))
                needed+=len(t)
                terms+=nedges
                angle+=reduced
                flux+=reduced*rho*f['tint']*f[power]/np.pi
                if i==0 and light=='light':
                    # Select up to three largest nontrivial faces per draw.
                    select=np.argsort(individual)[-3:]
                    samples.extend(p[t[select[individual[select]>1.e-10]]]-lamp)
            cost.append(times)
            print(i,light,'blocks',blocks,'mixed faces',mixed,'hemisphere faces',needed,'edges',terms,
                  'sr counting overlap',round(angle,5),'minimum hidden sr',round(max(0,angle-4*np.pi),5),
                  'unoccluded response',flux.round(4))
    print("mean seconds per lamp [boundary, direct]",np.mean(cost,axis=0))
    p=np.array(samples)
    u=p/np.linalg.norm(p,axis=2,keepdims=True)
    ref=abs(omega(*u.transpose(1,0,2)))
    errors=[abs(quadrature(p,n)-ref).max() for n in (16,64)]
    print('max cancellation abs sr',max_error,'quadrature faces',len(p),'max abs sr at 16,64',errors)
    if max_error>1.e-9 or errors[-1]>1.e-6:
        raise ValueError('check cancellation or quadrature convergence')


if __name__=='__main__':
    for path in sys.argv[1:]:
        screen(Path(path))
