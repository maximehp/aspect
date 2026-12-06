"""Double precision math control only. Independent direct integration over L
against the visible-normal weight used for a single metallic return in white sky."""
import json
import numpy as np

def check(nv,r):
    a=r*r
    vx=np.sqrt(1-nv*nv)
    gv=np.sqrt(nv*nv*(1-a*a)+a*a)
    def integrate(n):
        # Gauss in cos(theta), periodic midpoint in phi. F0=.6.
        mu,wt=np.polynomial.legendre.leggauss(n)
        nl=((mu+1)/2)[:,None]
        lx=np.sqrt(1-nl*nl)*np.cos((np.arange(4*n)+.5)*np.pi/(2*n))
        vh=np.sqrt((1+vx*lx+nv*nl)/2)
        nh=(nv+nl)/(2*vh)
        D=a*a/(np.pi*(1+(a*a-1)*nh*nh)**2)
        gl=np.sqrt(nl*nl*(1-a*a)+a*a)
        L=nl*D*(.6+.4*(1-vh)**5)/(2*(nl*gv+nv*gl))
        return float(np.pi*np.dot(wt,L.mean(axis=1)))
    seed=np.random.default_rng(208).random((32768,2))
    def estimate(n):
        x=(np.arange(n)+seed[:,0,None])/n
        phi=2*np.pi*(seed[:,1,None]+.618033989*np.arange(n))
        z=1-x*(1+nv/gv)
        t=np.sqrt(1-z*z)
        hx,hy,hz=a*(vx*a/gv+t*np.cos(phi)),a*t*np.sin(phi),nv/gv+z
        inv=1/np.sqrt(hx*hx+hy*hy+hz*hz)
        vh=(vx*hx+nv*hz)*inv
        nl=np.maximum(0,2*vh*hz*inv-nv)
        gl=np.sqrt(nl*nl*(1-a*a)+a*a)
        E=((.6+.4*(1-vh)**5)*nl*(nv+gv)/(nl*gv+nv*gl)).mean(axis=1)
        return dict(mean=float(E.mean()),sd=float(E.std()))
    return dict(nv=nv,rough=r,integrals=[integrate(n) for n in (128,256)],
                samples={n:estimate(n) for n in (1,4,16)})
if __name__=='__main__':
    print(json.dumps([check(nv,r) for nv in (1,.3,.05) for r in (.35,.65,1)],indent=1))
