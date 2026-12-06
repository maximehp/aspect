"""Independent double quadrature and float boundary stress. Correctness only."""
import numpy as np
def require(cond,msg):
    if not bool(cond):raise AssertionError(msg)
def stress():
    rng=np.random.default_rng(919010)
    n=100000
    u=rng.uniform
    # World emitter ranges include tiny distant lamps and near tangencies.
    d=10**u(-2,2,n);r=np.minimum(d-.0011,d*10**u(-3,-.002,n))
    cap=(r/d)**2/(1+np.sqrt(1-(r/d)**2))
    b=rng.integers(0,16,n);lo=b*cap/16;hi=(b+1)*cap/16
    k=np.clip(u(-2,2,n)*r/d,-1,1)
    h=.0003*u(-1,1,n)
    # Deliberately evaluate the GPU threshold at single precision.
    f=lambda x:x.astype('f4')
    D=f(d)**2-f(r)**2
    H=f(h)+6e-6*(1+f(d)+f(r))
    A=f(k)-H*f(d)/D;B=H*f(r)/D
    def end(q):
        q=f(q);z=1-q;s=np.sqrt(q*(2-q)).clip(1e-20)
        inv=(f(d)*z+f(d)*np.sqrt(np.maximum(0,(f(cap)-q)*(2-f(cap)-q))))/D
        return (H*inv-f(k)*z)/s,f(r)*z/(np.sqrt(D)*s)
    a,x=end(lo);c,y=end(hi)
    t=np.maximum(a,c)
    root=np.sqrt(np.maximum(0,(A-B)*(A+B)))
    interior=(B>0)&(A>B)&(y*root<=A+1e-5)&(x*root>=A-1e-5)
    t[interior]=np.maximum(t,-np.sqrt(D)*root/f(r))[interior]
    t[(lo==0)&(a>=-1e14)]=np.inf
    t+=4e-6
    limit=np.sqrt(1-k*k);dead=t<limit
    # Test the worst admitted azimuth at 67 latitudes including both rims.
    slack=np.inf
    for u0 in np.linspace(0,1,67):
        q=lo+(hi-lo)*u0;s=np.sqrt(q*(2-q))
        length=d*(1-q)-np.sqrt(np.maximum(0,r*r-d*d*s*s))
        margin=length[dead]*(k[dead]*(1-q[dead])+s[dead]*np.maximum(-limit[dead],t[dead]))-h[dead]
        slack=min(slack,margin.min())
    require(slack>0,'false dead interval')
    print('nonempty cuts, stationary tests, min slack',dead.sum(),interior.sum(),slack)
    # Verify cancellation-safe transverse first moment against a variable
    # substitution that resolves the axis square root before quadrature.
    t0=np.arccos(1-lo);t1=np.arccos(1-hi)
    theta=t1-t0
    J=.5*(theta-np.sin(theta)+(lo+hi-lo*hi+np.sin(t0)*np.sin(t1))*np.sin(theta))/(hi-lo)
    x,w=np.polynomial.legendre.leggauss(24)
    check=sum(wi*np.sin(t0+theta*(1+xi)*.5)**2 for wi,xi in zip(w,x))*theta*.5/(hi-lo)
    require(np.max(abs(J-check))<1e-9,'first moment')
    print('max moment error',np.max(abs(J-check)))
def openings():
    # Remove two overlapping outer shadows, count each once, and verify
    # narrow disconnected components survive as azimuth support. Their
    # widths need not reach a bin or the gap between ordinary rays.
    dead=[(0,.03),(.02,.17),(.1700004,.79),(.790002,1)]
    ends=sorted({0.,1.,*(x for a in dead for x in a)})
    live=[(a,b) for a,b in zip(ends,ends[1:]) if not any(u<(a+b)/2<v for u,v in dead)]
    require(live==[(.17,.1700004),(.79,.790002)],'lost an opening')
    width=np.array([b-a for a,b in live]);mass=width.sum()
    x=(np.arange(30000)+.5)/30000*mass
    i=np.searchsorted(width.cumsum(),x,side='right')
    phi=np.array(live)[i,0]+x-np.r_[0,width.cumsum()][i]
    require(all(not np.any((phi>a)&(phi<b)) for a,b in dead),'bad inverse')
    exact=sum((np.sin(2*np.pi*b)-np.sin(2*np.pi*a))/(2*np.pi) for a,b in live)
    require(abs(mass*np.cos(2*np.pi*phi).mean()-exact)<1e-12,'weighted integral')
    bins=np.arange(32)/32
    cells=~np.logical_or.reduce([(bins>=a)&(bins+1/32<=b) for a,b in dead])
    require(np.all(cells[(32*phi).astype(int)]),'packed omission')
    print('two gaps, exact and packed masses',mass,cells.mean())
def roots():
    rng=np.random.default_rng(81713)
    n=120000
    a=rng.uniform(-np.pi,np.pi,n);h=rng.uniform(-.999999,.999999,n)
    def octant(theta):
        x=np.cos(theta);y=np.sin(theta)
        t=np.minimum(abs(x),abs(y))/np.maximum(abs(x),abs(y))
        k=sum((t>=v).astype(int) for v in [.198912367,.414213562,.668178638])
        k=np.where(abs(y)>abs(x),7-k,k);k=np.where(x<0,15-k,k)
        return np.where(y<0,31-k,k)
    left=octant(a-np.arccos(h));right=octant(a+np.arccos(h))
    count=np.where(left==right,31*(h<0),(right-left-1)&31)
    for j in range(32):
        ix=(((j-left-1)&31)<count)
        for theta in 2*np.pi*(j+np.array([0.,.5,1.]))/32:
            require(np.all(np.cos(theta-a[ix])>=h[ix]-1e-8),'bad octant')
        require(not np.any(ix&(((a/(2*np.pi)+.5)%1)>=j/32)&(((a/(2*np.pi)+.5)%1)<(j+1)/32)),'opposite retained as dead')
    print('octant inequalities',n)
def conditioning():
    # Exhaust a discrete analogue of two adaptive draws, including two
    # overlapping witness shadows and an undiscovered dark component.
    p=np.array([.18,.11,.002,.32,.3,.001,.087])
    f=np.array([0.,0.,4.,0.,0.,2.,0.])
    model=np.array([.1,.4,.8,.6,.3,3.,.2])
    shadows=[(0,1,4),(1,3,4)]
    expected=p@f
    ordinary=signed=0.
    for i in range(len(p)):
        live=np.ones(len(p),dtype=bool)
        for shadow in shadows:
            if i in shadow:
                live[list(shadow)]=False
                break
        mass=p[live].sum()
        integral=p[live]@model[live]
        for j in np.flatnonzero(live):
            probability=p[i]*p[j]/mass
            ordinary+=probability*.5*(f[i]+mass*f[j])
            signed+=probability*.5*(f[i]+integral+mass*(f[j]-model[j]))
    require(abs(expected-ordinary)<1e-14 and abs(expected-signed)<1e-14,'conditional estimator')
    print('two-draw weighted mean',expected,ordinary,signed)
if __name__=='__main__':openings();stress();roots();conditioning()
