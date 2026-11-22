"""Hermite reduction of the point-lamp density with one source coordinate free.

Lengths are scaled by the in-plane separation of the two projected endpoints.
The conjugate coordinate is independent during integration. This exposes
the algebraic residue carried by this particular density, including the
actual receiver-cosine numerator, before restricting to the moving boundary.
"""
import mpmath as mp

def primitive(z,eta,H,K,alpha,beta,gamma):
    """One local analytic branch away from its poles and logarithmic cut."""
    v=mp.sqrt(z*eta+H)
    d=H+z*(1-K/(z-1))
    w=mp.sqrt(d)
    m=beta/z
    n=gamma+alpha*z-m*H
    J=mp.log((v-w)/(v+w))/(2*w)
    return (2*z/(z-1)**2)*(-n/(d*d*v)-(m+n/d)*v/(2*d*(v*v-d))-(m*d+3*n)*J/(2*d*d))

def branch_data(H,K):
    """The four branch points are two distinct real roots, 1, and infinity."""
    if H<=0 or K<=0:raise ValueError('Endpoints must have positive plane heights')
    disc=(1+H-K)**2+4*K
    return disc, 1+H-K

def verify_identity():
    import sympy as s
    z,v,d,m,n=s.symbols('z v d m n',nonzero=True)
    w=s.symbols('w',nonzero=True)
    J=s.log((v-w)/(v+w))/(2*w)
    A=-n/(w**4*v)-(m+n/w**2)*v/(2*w**2*(v*v-w*w))-(m*w*w+3*n)*J/(2*w**4)
    f=(m*v*v+n)/(v*v*(v*v-w*w)**2)
    assert s.cancel(A.diff(v)-f)==0
    assert s.simplify(s.residue(f,v,w)+(m*w*w+3*n)/(4*w**5))==0
    H,K=s.symbols('H K',positive=True)
    U=z*z+(H-1-K)*z-H
    assert s.expand(U.subs(z,1)+K)==0
    assert s.expand(s.discriminant(U,z)-branch_data(H,K)[0])==0
