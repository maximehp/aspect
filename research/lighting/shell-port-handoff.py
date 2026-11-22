"""Compare a published shell-symbol law with original visible chord equations.
uv run --with mpmath --with numpy --with scipy research/lighting/shell-port-handoff.py
"""
import json
from time import perf_counter
import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss, legval

mp.mp.dps=48
order=26
nodes=128
r=mp.mpf('.25')
source_r=mp.mpf('.23')
rho_i,rho_o=mp.mpf('.43'),mp.mpf('.57')
eye,mu0,focal=map(mp.mpf,('.74','.97','.20'))
def generating(t,a):
    # Outer radius is one. Return inner<-outer and outer<-outer geometric laws.
    u0=1-t
    u1=mp.sqrt(1-2*t*a+t*t)
    s=mp.sqrt((1-t/a)*(1-a*t))
    eta=-s*s
    d0=(1-a)**2
    d1=1-a*a
    logdiff=(mp.log(d1/d0)+2*(mp.log(u0+s)-mp.log(u1+s)))/(2*s)
    prim=(u1/(t*d1/a)-u0/(t*d0/a)+logdiff)/(2*eta)
    cross=((1-a*a)**2*t*t/(a*a)*prim-(u1-u0))/(2*a*t)
    v0=2*a*a-1
    same=(mp.sqrt(1-2*t*v0+t*t)-u0)/(2*t)
    return cross,same

def camera_moments():
    # P_l(eye+d) in powers of positive depth d.
    lo,hi=mu0-eye,1-eye
    def power(j):
        return mp.log(hi/lo) if j==-1 else (hi**(j+1)-lo**(j+1))/(j+1)
    result=[]
    prev,cur=[],[mp.mpf(1)]
    for n in range(order+1):
        val=sum(v*((1-eye**2)*power(j-3)-eye*power(j-2)) for j,v in enumerate(cur))
        result.append(2*mp.pi*focal**2*val)
        new=[mp.mpf(0)]*(len(cur)+1)
        for j,v in enumerate(cur):
            new[j]+=(2*n+1)*eye*v/(n+1)
            new[j+1]+=(2*n+1)*v/(n+1)
        for j,v in enumerate(prev):
            new[j]-=n*v/(n+1)
        prev,cur=cur,new
    return result

def run(ratio):
    started=perf_counter()
    a=mp.mpf(ratio)
    roots=[mp.exp(2j*mp.pi*j/nodes) for j in range(nodes)]
    pairs=[generating(r*w,a) for w in roots]
    inner,outer=[],[]
    zero=None
    for n in range(order+1):
        c,s=[mp.re(sum(v[k]*w**(-n) for v,w in zip(pairs,roots)))/(nodes*r**n) for k in (0,1)]
        if n==0: zero=[float(c),float(s)]
        e=(2*n+1)*source_r**n
        o=e/(1-rho_o*s-rho_o*rho_i*a*a*c*c)
        outer.append(o)
        inner.append(rho_i*c*o)
    cam=float(sum(c*m for c,m in zip(outer,camera_moments())))
    i,o=map(lambda v:np.array(v,float),(inner,outer))
    field_s=perf_counter()-started
    af=float(a)
    nodes1,w=leggauss(55)
    theta=2*np.pi*np.arange(64)/64
    def original_leg(z,ri,rj,li,ni,nj):
        cutoff=af if ri!=rj else 2*af*af-1
        mu=(1-cutoff)/2*nodes1+(1+cutoff)/2
        r2=ri*ri+rj*rj-2*ri*rj*mu
        cosine_i=np.maximum(0,ni*(rj*mu-ri))
        cosine_j=np.maximum(0,nj*(ri*mu-rj))
        k=cosine_i*cosine_j/(np.pi*r2*r2)
        if ri==rj:
            k*=ri*np.sqrt((1+mu)/2)>af
        src_z=z*mu[:,None]+np.sqrt((1-z*z)*(1-mu*mu))[:,None]*np.cos(theta)
        return np.pi*(1-cutoff)*rj*rj*np.dot(w,k*legval(src_z,li).mean(axis=1))
    residual=[]
    for z in [-.63,.17,.85]:
        emission=float((1-source_r**2)/(1-2*source_r*z+source_r**2)**1.5)
        residual += [legval(z,i)-float(rho_i)*original_leg(z,af,1,o,1,-1),
            legval(z,o)-emission-float(rho_o)*(original_leg(z,1,af,i,-1,1)+original_leg(z,1,1,o,-1,-1))]
    # Independent camera rays in image radius. The eye sees this cap directly.
    ec,fc,c0=map(float,(eye,focal,mu0))
    edge=fc*np.sqrt(1-c0*c0)/(c0-ec)
    radius=edge*(nodes1+1)/2
    slope=(radius/fc)**2
    depth=(-ec+np.sqrt(ec*ec+(1+slope)*(1-ec*ec)))/(1+slope)
    image=float(np.pi*edge*np.dot(w,radius*legval(ec+depth,o)))
    err=float(max(abs(np.array(residual))))
    assert abs(zero[0]-1)<1e-14 and abs(zero[1]-(1-af*af))<1e-14
    assert err<2e-12 and abs(image-cam)<2e-13
    return dict(radius_ratio=ratio,geometric_zero=zero,inner_at_017=legval(.17,i),
        outer_at_017=legval(.17,o),camera_integral=cam,ray_camera=image,max_chord_residual=err,
        arithmetic_s=field_s)
print(json.dumps({'valuation_degree':order,'cauchy_nodes':nodes,'poses':[run('.50'),run('.63')]},indent=2))
