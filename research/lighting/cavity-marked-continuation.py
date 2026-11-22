"""Exact formal join and numerical native gain check. Neither publishes a field."""
from fractions import Fraction as F
from math import asinh, ceil, comb, exp, hypot, log, pi, sqrt
from pathlib import Path
import json
import runpy

import numpy as np
from scipy import fft

HERE = Path(__file__).resolve().parent
H = .04
SPAN = hypot(4.51, 2.92)
G = sqrt(.82*.92)
V = sqrt(1-G*G)
U = G/(1+V)


def budgets():
    r = exp(-2*asinh(H/SPAN))
    source = 30*sqrt(.82)/5.6**2
    norm = sqrt(6.8*3.7)*source
    half = 5.e-7
    point_bound = 2*G*norm/(H*sqrt(3*pi)*V*(1-U))
    m = ceil(log(half/point_bound)/log(U))-1

    def leg_bound(R):
        return 16*H**2*r**2*R/(SPAN**2*(1-(r*R)**2)**2)

    R = 1.00095
    bound = source/(1-G*leg_bound(R))
    full_grade = ceil(log(bound/(1.e-6*(1-1/R)))/log(R))-1
    R = 1.008
    a = leg_bound(R)
    v = U*(a+hypot(a,1))
    bound = source*G*a*(1+2*sum(v**j for j in range(1,m+1)))/V
    spatial_grade = ceil(log(bound/(half*(1-1/R)))/log(R))-1
    print("joint grade, gain degree, separated spatial grade", full_grade, m, spatial_grade)
    print("gain tail, spatial tail",point_bound*U**(m+1),bound*R**(-spatial_grade-1)/(1-1/R))
    return m


def formal_join():
    # A rational patch test of the matrix-valued identities, independent of
    # any quadrature or claim that a finite matrix describes the continuum.
    nmax, r = 8, F(1,3)
    x = [F(0),F(1),F(1,3),F(2,3),F(-1,4)]
    gains = [F(4,5),F(4,5),F(9,10),F(9,10),F(7,10)]
    areas = [F(1,5),F(1,4),F(1,9),F(1,8),F(1,17)]
    source = np.array([[F(3,4)],[F(2,7)],[0],[0],[0]],dtype=object)

    def zeros(n, m):
        return np.full((n,m),F(0),dtype=object)

    def multiply(left, right):
        return [sum(left[i]@right[k-i] for i in range(k+1)) for k in range(nmax+1)]

    def response(legs):
        rows = [np.eye(legs[0].shape[0], dtype=int).astype(object)]
        for n in range(1,nmax+1):
            rows.append(sum(legs[i]@rows[n-i] for i in range(1,n+1)))
        return rows

    # Freeze the two old sides before constructing the new links.
    raw = [zeros(4,4) for _ in range(nmax+1)]
    for i in range(4):
        for j in range(4):
            if (i<2)==(j<2):
                continue
            d = (x[i]-x[j])**2
            for n in range(1,nmax+1):
                raw[n][i,j] = gains[i]*areas[j]*(-1)**(n-1)*n*d**(n-1)
    old = [np.eye(4,dtype=int).astype(object)] + [zeros(4,4) for _ in range(nmax)]
    power = raw
    for ell in range(1,nmax+1):
        for n in range(ell,nmax+1):
            k = 2*(n+ell)
            for j in range(n,nmax+1):
                old[j] += power[n]*((1-r)**k*comb(k+j-n-1,j-n)*r**(j-n))
        power = multiply(power, raw)

    # Separately expand the accelerated rational *bare* links, then solve
    # the joint original matrix equations in the truncated polynomial ring.
    joined = [zeros(5,5) for _ in range(nmax+1)]
    for i in range(5):
        for j in range(5):
            if (i<2)==(j<2):
                continue
            t = 1-2*(x[i]-x[j])**2/3
            denominator = np.convolve([1,-2*r*t,r*r],[1,-2*r*t,r*r])
            for n in range(1,nmax+1):
                rhs = gains[i]*areas[j]*(1-r)**4 if n==1 else 0
                joined[n][i,j] = rhs-sum(denominator[k]*joined[n-k][i,j]
                                          for k in range(1,min(4,n)+1))
    b = [a[4:,:4] for a in joined]
    c = [a[:4,4:] for a in joined]
    driven = [a@source[:4] for a in old]
    recovery = multiply(old,c)
    first = multiply(b,driven)
    third = multiply(response(multiply(b,recovery)),first)
    returned = multiply(recovery,third)
    direct = [a@source for a in response(joined)]
    for n in range(nmax+1):
        assert np.array_equal(np.vstack((driven[n]+returned[n],third[n])),direct[n])
    assert third[3][0,0]!=first[3][0,0] and np.all(returned[3][2:]!=0)
    print("formal coupled grades exactly equal",nmax+1,"first feedback nonzero at grade 3")


def native_gain_test(m):
    # Test the physical gain summation alone on the existing reference mesh.
    # No finite-mesh quantity enters the analytic continuation or its bounds.
    old = runpy.run_path(HERE/'attach-cavity-reference.py')
    common = old['common']
    reference = json.loads((HERE.parents[1]/'benchmarks/frozen-cavity-attachment.json').read_text())
    ref = reference['physical_10mm']['rho_cases']
    strip = common.load_strip()
    scene = strip.studio(24)
    step = .01
    x = -3.4+step*(np.arange(680)+.5)
    y = step*(np.arange(370)+.5)
    X,Y = np.meshgrid(x,y,indexing='ij')
    P = (X>-.61)&(X<1.11)&(Y>.96)&(Y<2.92)
    J = (X>-.81)&(X<-.65)&(Y>2.07)&(Y<2.23)
    shape = tuple(fft.next_fast_len(2*n) for n in X.shape)
    dx,dy = [step*np.minimum(np.arange(n),n-np.arange(n)) for n in shape]
    kernel = fft.rfft2(step**2*H**2/(pi*(H**2+dx[:,None]**2+dy**2)**2))
    def leg(f):
        return fft.irfft2(kernel*fft.rfft2(f,s=shape),s=shape)[:len(x),:len(y)]
    lamp = np.zeros_like(X)
    for a in (np.arange(4)+.5)/4-.5:
        for b in (np.arange(4)+.5)/4-.5:
            for i in range(0,len(x),64):
                sl = slice(i,i+64)
                lamp[sl] += common.lamp_at_wall(strip,X[sl]+a*step,Y[sl]+b*step,scene)/16
    wall = np.column_stack((X.ravel(),Y.ravel()))
    rows = old['readouts'](wall,wall[P.ravel()],wall[J.ravel()],step**2,step**2,step**2,H,.92,.82)
    drive = np.stack((lamp/sqrt(.82),np.zeros_like(lamp)))
    for gain in (0.,.35,.70):
        mid = np.sqrt(.92*P+gain*J)
        def normalized_transfer(f):
            return np.stack((leg(mid*f[1]),mid*leg(f[0])))*sqrt(.82)/G
        prev = drive
        curr = normalized_transfer(drive)
        value = prev+2*U*curr
        for k in range(2,m+1):
            prev,curr = curr,2*normalized_transfer(curr)-prev
            value += 2*U**k*curr
        w = value[0]*sqrt(.82)/V
        pj = value[1]*mid/V
        observed = old['observe'](rows,pj[P],w.ravel(),pj[J],gain,False,0.)
        if not gain:
            first = rows[3]@w.ravel()
        returned = observed[4]-gain*first[0]
        case = ref[str(gain)]
        err = max(abs(observed-np.array(case['values'])))
        print("native gain",gain,"adjacent paper, wall, J, region, return at J",*observed[[1,3,4,7]],returned,
              "max readout difference",err)
        assert err<2.e-8 and abs(returned-case['collector_after_return'][0])<2.e-8


def check_radial_action():
    # Native rectangles, a degree-three test law. Only test the arithmetic of
    # the joins. The original rational optical kernel has infinite degree.
    from math import cosh, factorial, log2, tanh
    from numpy.polynomial.legendre import leggauss
    from scipy.signal import fftconvolve

    n, k = 1650, 1580
    mu = 2*asinh(H/SPAN)
    alpha = k*tanh(k*mu)/(n*tanh(n*mu))
    delta = (1/cosh(k*mu)+alpha/cosh(n*mu))/(1-alpha)
    defect = 2*delta/(1+delta)
    error = defect*G*(30*sqrt(.82)/5.6**2)/(1-G)**2
    bits = (2*n-1+log2(alpha/((1-alpha)*(1+delta)*cosh(n*mu)))
            +2*log2(1+(H/SPAN)**2))
    print("radial degree, rank, material-independent relative defect, point error, monomial log2 condition",
          n-2,(n-1)**2,defect,error,bits)

    p = (-.61,1.11,.96,2.92)
    w = (-3.4,3.4,0.,3.7)
    j = (-.81,-.65,2.07,2.23)
    coeff = .06*np.array([1.,-.5,.35,-.125])
    d = len(coeff)-1
    fac = np.array([factorial(i) for i in range(2*d+4)],dtype=float)

    def aperture(box, size):
        x0,x1,y0,y1 = box
        corners = [(complex(x,y)/SPAN,sx*sy) for x,sx in ((x0,-1),(x1,1))
                   for y,sy in ((y0,-1),(y1,1))]
        # f[a,b] = M[a,b]/(a! b!). Fill by increasing b at fixed a+b.
        out = np.zeros((size,size),complex)
        for total in range(2*size-1):
            previous = [0j,0j]
            for b in range(total+1):
                a = total-b
                corner = sum(sign*z**(a+2)*z.conjugate()**b for z,sign in corners)/1j
                term = corner/(factorial(a+2)*factorial(b))+previous[b%2]
                previous[b%2] = term
                if max(a,b)<size:
                    out[a,b] = term*factorial(a)*factorial(b)
        return SPAN**2*out

    def transfer(mom):
        out = np.zeros((d+1,d+1),complex)
        c = coeff*fac[:d+1]**2
        for offset in range(-d,d+1):
            lo = max(0,offset)
            span = d+1-abs(offset)
            # i-j=offset, so source indices have difference -offset.
            b0,a0 = max(0,offset),max(0,-offset)
            a_idx,b_idx = np.arange(span)+a0,np.arange(span)+b0
            kernel = mom[a_idx,b_idx]/(fac[a_idx]*fac[b_idx])
            conv = np.convolve(c,kernel[::-1])
            for i in range(lo,lo+span):
                jj = i-offset
                out[i,jj] = ((-1)**(i+jj)*conv[max(i,jj)+span-1]
                             /(fac[i]*fac[jj]))
        return out

    def restrict(poly, moments):
        return fftconvolve(moments,poly[::-1,::-1],mode='valid')

    def nodes(box):
        a,b,c,e = box
        v,q = leggauss(8)
        z = ((a+b+(b-a)*v[:,None])/2 + 1j*(c+e+(e-c)*v[None,:])/2)
        return z.ravel(), ((b-a)*(e-c)*np.outer(q,q)/4).ravel()

    wall = aperture(w,2*d+1)
    union = .92*aperture(p,2*d+1)+.70*aperture(j,2*d+1)
    # Horizontal affine source, signed on part of the wall.
    source = wall[:d+1,:d+1]+SPAN*(wall[1:d+2,:d+1]+wall[:d+1,1:d+2])/2
    first = transfer(source)
    back = transfer(restrict(first,union))*.82
    last = transfer(restrict(back,wall))
    zw,ww = nodes(w)
    zp,wp = nodes(p)
    zj,wj = nodes(j)
    pts = np.r_[zp,zj]
    weights = np.r_[.92*wp,.70*wj]
    def links(y,x):
        return np.polynomial.polynomial.polyval(abs(y[:,None]-x[None,:])**2/SPAN**2,coeff)
    forward = links(pts,zw)
    original = forward@(ww*(1+zw.real))
    middle = .82*forward.T@(weights*original)
    probe = -.609+2.09j
    expected = (links(np.array([probe]),zw)@(ww*middle))[0]
    ij = np.arange(d+1)
    check = (probe/SPAN)**ij@last@(probe.conjugate()/SPAN)**ij
    print("three polynomial links at the hidden probe",check, "direct area value",expected)
    assert abs(check-expected)<2.e-13 and abs(expected)>1.e-7


if __name__=='__main__':
    check_radial_action()
    formal_join()
    native_gain_test(budgets())
