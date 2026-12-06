"""Double-precision conditional check, independent radial topology and quadrature.

Integrate the supplied Boolean support. This cannot verify geometric discovery.
"""
import numpy as np
from functools import lru_cache

@lru_cache(None)
def rule(n):
    return np.polynomial.legendre.leggauss(n)

def cuts(a):
    # Visibility transitions on the near cap occur at a stationary
    # latitude of a support circle or a shared point of two circles.
    k=a[24:27];r=np.sqrt(a[41]);d=a[42];cap=a[43];rho=r/d
    m=int(a[64:65].astype('f4').view('u4')[0])
    e=a[48:64].reshape(4,4)[:m,:3]
    n=e/np.linalg.norm(e,axis=1)[:,None];h=n@(.0003*a[4:7]-a[:3])/r
    z=[-1.,-rho]
    for i,(v,b) in enumerate(zip(n,h)):
        if abs(b)>=1:continue
        c=k@v;w=np.sqrt(max(0,(1-c*c)*(1-b*b)))
        z.extend([b*c-w,b*c+w])
        for j in range(i):
            t=np.cross(v,n[j]);t2=t@t
            if t2<1e-24:continue
            p=(b*np.cross(n[j],t)+h[j]*np.cross(t,v))/t2
            if p@p>1:continue
            s=np.sqrt(max(0.,(1-p@p)/t2))*(t@k)
            z.extend([p@k-s,p@k+s])
    z=np.clip(z,-1.,-rho)
    den=np.sqrt(1+2*rho*z+rho*rho)
    q=rho*rho*(1-z*z)/(den*(den+1+rho*z))
    return e,np.unique(np.r_[0,np.clip(q,0,cap),cap])

def integrate(row,n,diffuse=False,witness=False):
    # Preserve packed integers and reconstruct a consistent chart in double.
    truth=int(row[65:66].view('u4')[0])
    a=row.astype('f8')
    a[42]=np.linalg.norm(a[:3]);a[40]=a[42]**2
    a[24:27]=a[:3]/a[42]
    k=a[24:27];x=a[28:31];x-=k*(x@k);x/=np.linalg.norm(x)
    y=np.cross(k,x);a[32:35]=y
    a[43]=(a[41]/a[40])/(1+np.sqrt(1-a[41]/a[40]))
    e,t=cuts(a)
    # Smooth square-root pair creation with a cosine radial mapping.
    u,v=rule(n);phi=np.pi*.5*(u+1);width=np.diff(t)[:,None]*.5
    q=(t[:-1,None]+width*(1-np.cos(phi))).ravel()
    radial=(width*np.sin(phi)*(.5*np.pi)*v/a[43]).ravel()
    z=1-q;s=np.sqrt(q*(2-q));d=a[42]*z-np.sqrt(np.maximum(0,a[41]-a[40]*s*s))
    h=e@(.0003*a[4:7])-np.outer(d*z,e@k)
    A=e@x;B=e@y;span=np.outer(d*s,np.hypot(A,B))
    half=np.arccos(np.clip(h/np.maximum(1e-30,span),-1,1))
    mid=np.arctan2(B,A)
    nodes=np.sort(np.c_[np.zeros(q.size),(mid-half)%(2*np.pi),(mid+half)%(2*np.pi),np.full(q.size,2*np.pi)],axis=1)
    l=nodes[:,:-1];r=nodes[:,1:];c=.5*(l+r)
    bits=(((np.cos(c)[:,:,None]*A+np.sin(c)[:,:,None]*B)*(d*s)[:,None,None]>=h[:,None,:])*(1<<np.arange(len(e)))).sum(2)
    i,j=np.nonzero((((truth>>bits)&1)==0)&(r>l))
    if not len(i):return [] if witness else (np.zeros(3),np.zeros(3),0.)
    b=.5*(r-l)[i,j];mid=c[i,j];az=mid[:,None]+b[:,None]*u
    if witness:
        ranks=np.argsort(radial[i]*b)[::-1][:16]
        rays=z[i[ranks],None]*k+s[i[ranks],None]*(np.cos(mid[ranks,None])*x+np.sin(mid[ranks,None])*y)
        return (rays*d[i[ranks],None]-.0003*a[4:7]).tolist()
    w=z[i,None,None]*k+s[i,None,None]*(np.cos(az)[:,:,None]*x+np.sin(az)[:,:,None]*y)
    weight=(radial[i]*b/(2*np.pi))[:,None,None]*v[None,:,None]
    N,V,diff,f0=a[4:7],a[8:11],a[16:19],a[20:23]
    nv,gv,aa=a[44:47];H=w+V;H/=np.linalg.norm(H,axis=2)[:,:,None]
    nl=np.clip(w@N,0,1);nh=np.clip(H@N,0,1);vh=np.clip(H@V,0,1)
    D=aa/(nh*nh*(aa-1)+1)**2;G=.5/np.maximum(1e-7,nl*gv+nv*np.sqrt(nl*nl*(1-aa)+aa))
    F=f0+(1-f0)*(1-vh[:,:,None])**5
    rgb=nl[:,:,None]*((1-F)*diff+(D*G)[:,:,None]*F)
    if diffuse:rgb=nl[:,:,None]*diff
    return (weight*rgb).sum((0,1)),(weight*w).sum((0,1)),weight.sum()

def verify(a,scale,x,ids,diffuse):
    # Sort by actual launch and lamp rather than nondeterministic append.
    ix=np.lexsort((a[:,68],a[:,38],a[:,37],a[:,36]))
    # Uniform ranks and targeted high disagreement reported separately.
    p=(x[ids['Deep1']]+x[ids['Deep2']])*.5
    checks=[('grid',ix[np.linspace(0,len(ix)-1,min(len(ix),256),dtype=int)]),
                    ('extreme',np.argsort(abs(x[ids.get('Contour',ids['Zone42_8'])]-p).max(1))[-16:])]
    if 'Snap42_8' in ids:checks.append(('all',ix))
    for label,j in checks:
        lo=np.array([integrate(a[i],16,diffuse)[0] for i in j])*scale[j]
        high=[integrate(a[i],32,diffuse) for i in j]
        hi=np.array([r[0] for r in high])*scale[j]
        mass=np.array([r[2] for r in high])
        print('double',label,len(j),'dark',int((mass==0).sum()),'thin',int(((mass>0)&(mass<.01)).sum()),flush=True)
        for name,v in [('order16',lo),('hardware',p[j])]+[(k,x[ids[k],j]) for k in ['N64','Trig64','Band64','Warp64','Contour','Closed','Edge32','CV32','Fan42_32','Fan63_64','Zone42_8','Zone63_32','Snap42_8','Snap63_32'] if k in ids]:
            print('conditional',label,name,np.mean((v-hi)**2)**.5,abs(v-hi).max(),int(((v.max(1)<=0)&(mass>0)).sum()),int(((v.max(1)>0)&(mass==0)).sum()),flush=True)

def fixture():
    # Axisymmetric cap, analytic complete projected mean and mirror
    # halves. Four planes remove a centered rectangular hole.
    a=np.zeros(72,'f4');a[2]=4;a[6]=a[10]=a[26]=a[44]=a[45]=1
    a[28]=a[33]=1;a[16:19]=.7;a[46]=.5;a[41]=1
    a[48:64].reshape(4,4)[:,:3]=[[1,0,.04],[-1,0,.04],[0,1,.04],[0,-1,.04]]
    a[64:66].view('u4')[:]=[4,0]
    _,v,m=integrate(a,40)
    np.testing.assert_allclose(v,[0,0,(1+np.sqrt(15/16))/2],atol=1e-10)
    assert abs(m-1)<1e-10
    a[65:66].view('u4')[0]=1<<15
    y,v,m=integrate(a,32);assert 0<m<1
    a[65:66].view('u4')[0]^=65535
    z,w,n=integrate(a,32);assert abs(n+m-1)<1e-10
    np.testing.assert_allclose(v+w,[0,0,(1+np.sqrt(15/16))/2],atol=1e-10)
    a[48:64].reshape(4,4)[:,2]=1e-5
    assert 0<integrate(a,32)[2]<1e-7
    print('closed cap, complementary hole and narrow positive controls passed')
if __name__=='__main__':fixture()

def disputed(a,scale,x,ids):
    p=x[ids['Deep1']].max(1);q=x[ids['Deep2']].max(1)
    for mode in ['Trig64','Zone42_8','Warp64','Snap42_8','Snap63_32']:
        y=x[ids[mode]].max(1)
        for label,bad in [('added',(p==0)&(q==0)&(y>0)),('lost',(p>0)&(q>0)&(y<=0))]:
            ix=np.flatnonzero(bad)
            if not len(ix):continue
            lo=np.array([integrate(a[i],16)[0] for i in ix])*scale[ix]
            hi=np.array([integrate(a[i],32)[0] for i in ix])*scale[ix]
            print('disputed',mode,label,len(ix),'conditional positive',int((hi.max(1)>0).sum()),'peak estimated, conditional, error, split',y[ix].max(),hi.max(),abs(hi-x[ids[mode],ix]).max(),abs(hi-lo).max(),flush=True)
