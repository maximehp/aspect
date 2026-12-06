"""Independent real-arithmetic screens for budget.metal. No GPU required."""
import numpy as np

def display(x):
    p=(1.65*np.maximum(0,x))**1.24
    return 255*(p/(p+.74))**(1/2.2)

def allowance(centre,tol):
    t=np.maximum(0,tol-.05)
    y=(t/255)**2.2
    return np.maximum((.74*y/(1-y))**(1/1.24)/1.65,centre*t/(59+t))

def replacement_radius(lo,hi,fallback,weights):
    """Full and cheaper paths share every term outside this interval.
    A signed mixed response or removal can affect either side of the fallback.
    Unknown support forces the caller to keep the full operation.
    """
    if np.any(lo>hi) or any(not np.isfinite(a).all() for a in (lo,hi,fallback,weights)):
        raise ValueError('unknown support')
    return np.sum(np.abs(weights)*np.maximum(abs(lo-fallback),abs(hi-fallback)),axis=-1)

def check():
    rng=np.random.default_rng(208)
    n=100000
    for t in (0,.05,.1,1,4,30,127,255):
        c=10**rng.uniform(-10,5,n)*rng.choice([-1,1],n)
        r=allowance(c,t)
        for end in (c-r,c+r):
            assert np.max(abs(display(end)-display(c)))<=t+1e-10
    # Three unsigned or signed candidate differences through a changing linear
    # downstream consumer. Verify all eight endpoints including cancellation.
    shape=(n,3)
    lo,w,cheap=rng.normal(size=(3,*shape))
    hi=lo+rng.exponential(size=shape)
    exposure=10**rng.uniform(-7,1,n)
    r=exposure*replacement_radius(lo,hi,cheap,w)
    centre=exposure*(np.sum(w*cheap,axis=1)+rng.normal(size=n))
    keep=r<=allowance(centre,4)
    assert np.any(keep) and not np.all(keep)
    for i in range(8):
        actual=np.where(i&(1<<np.arange(3)),hi,lo)
        delta=exposure*np.sum(w*(actual-cheap),axis=1)
        assert np.all(abs(delta)<=r+1e-12)
        assert np.all(abs(display(centre+delta)-display(centre))[keep]<=4)
    # A replacement can remove bright light even if the true path is black.
    assert replacement_radius(np.array([0]),np.array([0]),np.array([2]),np.array([1]))==2
    try:replacement_radius(lo,hi,cheap,np.array([np.inf]))
    except ValueError:pass
    else:raise AssertionError('unsupported interval admitted')
    # Incident lamp factor in the compiled rough dielectric law.
    aa=rng.uniform(.065,1,n)**4
    nv=rng.uniform(.001,1,n)
    nl,nh,vh,vis,c=rng.random((5,n))
    gv=np.sqrt(nv**2*(1-aa)+aa)
    D=aa/(1+nh**2*(aa-1))**2
    G=.5/(nl*gv+nv*np.sqrt(nl**2*(1-aa)+aa))
    F=.04+.96*(1-vh)**5
    assert np.all(nl*vis*((1-F)*c+D*G*F)<=np.maximum(nl*c,.5*D/(gv+nv))+1e-12)
    print('display, signed replacement, unknown support and lamp checks passed')

if __name__=='__main__':check()
