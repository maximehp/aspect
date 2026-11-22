"""Research verification of the fixed-size probes and the specified continuous connector.

Run from the repository root with mpmath. Finite differences and quadrature
below independently check the scalar-program identities, never define a field.
"""
import json
from functools import lru_cache
from pathlib import Path
from time import perf_counter
import mpmath as mp

mp.mp.dps = 44
D = mp.mpf
ZERO, ONE = D(0), D(1)
TURN = D(".47")
WIDTH = (D(".17"), D(".19"))
CENTERS = (D(".13"), D(".63"))
EPS = D(".00001")


@lru_cache(maxsize=1024)
def airy_pair(x):
    return mp.airyai(x), mp.airyai(x, 1), mp.airybi(x), mp.airybi(x, 1)


def transfer(sigma, a, b, s, t):
    if s == t:
        return mp.eye(2)
    if not b:
        k = mp.sqrt(sigma*a)
        v = (t-s)*mp.sinc(k*(t-s))
        return mp.matrix([[mp.cos(k*(t-s)), v], [-k*k*v, mp.cos(k*(t-s))]])
    k = mp.sign(b)*mp.root(abs(sigma*b), 3)
    def frame(z):
        ai, aip, bi, bip = airy_pair(-sigma*(a+b*z)/k**2)
        return mp.matrix([[ai, bi], [-k*aip, -k*bip]])
    left = frame(s)
    adj = mp.matrix([[left[1,1], -left[0,1]], [-left[1,0], left[0,0]]])
    return frame(t)*adj*(-mp.pi/k)


def intervals(probes):
    cuts = {ZERO, TURN, ONE}
    for c, width, ramp, q in probes:
        cuts.update((c,c+width))
    ordered = sorted(cuts)
    for s,t in zip(ordered, ordered[1:]):
        mid = (s+t)/2
        a,b = (D(".37"),D(".22")) if mid<TURN else (D(".63"),D("-.18"))
        for c, width, ramp, q in probes:
            if c < mid < c+width:
                a += q*(1+c/width) if ramp else q
                b -= q/width if ramp else ZERO
        yield s,t,a,b


def propagate(sigma, probe_list, initial, start, end):
    state = mp.matrix(initial)
    pieces = list(intervals(probe_list))
    for lo,hi,a,b in pieces if start<=end else reversed(pieces):
        s = max(lo,min(start,end))
        t = min(hi,max(start,end))
        if s < t:
            state = transfer(sigma,a,b,s,t)*state if start<=end else transfer(sigma,a,b,t,s)*state
    return state


def check(params):
    g,M,sigma = params
    def energy(pulses):
        y,yp = propagate(sigma,pulses,[1,0],ZERO,ONE)
        return -g*g*yp/(sigma*y+M*yp)
    @lru_cache(maxsize=None)
    def measure(c,d,grade_left,grade_right):
        # Central gain derivatives of the complete scalar readout. The
        # translated supports have their same fixed widths on every call.
        def val(q,p):
            return energy(((c,WIDTH[0],grade_left,q),(d,WIDTH[1],grade_right,p)))
        if grade_right is None:
            return (val(EPS,0)-val(-EPS,0))/(2*EPS)
        return sum(i*j*val(i*EPS,j*EPS) for i in [-1,1] for j in [-1,1])/(4*EPS**2)
    def lower_end(reader,c,width):
        return reader(c,False)/width-(reader(c+EPS,True)-reader(c-EPS,True))/(2*EPS)
    c,d = CENTERS
    u_recovered = mp.sqrt(lower_end(lambda x,q:measure(x,d,q,None),c,WIDTH[0]))
    h_recovered = lower_end(lambda x,q:lower_end(lambda z,p:measure(x,z,q,p),d,WIDTH[1]),c,WIDTH[0])/2
    def left(t):
        return propagate(sigma,(),[1,0],ZERO,t)
    def right(t):
        return propagate(sigma,(),[M/sigma,-1],ONE,t)
    end = left(ONE)
    W = end[0]+M/sigma*end[1]
    def x(t):
        return g*left(t)[0]/W
    def xp(t):
        return g*left(t)[1]/W
    def green(s,t):
        return sigma*left(min(s,t))[0]*right(max(s,t))[0]/W
    # Direct split quadrature of the original label kernel, with affine material.
    def check_drive(s):
        def integrand(t):
            r = D(".37") + D(".22")*t if t<TURN else D(".63")-D(".18")*t
            return (M+sigma*(1-max(s,t)))*r*x(t)
        return abs(x(s)-g-mp.quadgl(integrand, sorted({ZERO,TURN,s,ONE})))
    residual = max(check_drive(t) for t in [ZERO,c,d,ONE])
    h_ref = x(c)*green(c,d)*x(d)
    cross_det = green(c,d)*green(c+D(".03"),d+D(".05"))-green(c,d+D(".05"))*green(c+D(".03"),d)
    # A tilted trapezoidal window on a stripe, in affine (t,v) coordinates.
    # The lower and upper v edges are affine. Test the signed paper term Jj.
    lo,hi = D(".12"),D(".39")
    def integral_weighted_derivative(d0,d1):
        z,half = (lo+hi)/2,(hi-lo)/2
        a,b = D(".37"),D(".22")
        coeff = [x(z),xp(z)]
        moment = ZERO
        for n in range(75):  # arithmetic-only evaluation of the endpoint primitive
            inverse_square = lambda k: (-1)**k*(k+1)*(d1/(d0+d1*z))**k/(d0+d1*z)**2
            if n%2 == 0:
                product = sum((i+1)*coeff[i+1]*inverse_square(n-i) for i in range(n+1))
                moment += 2*product*half**(n+1)/(n+1)
            coeff.append(-sigma*((a+b*z)*coeff[n]+(b*coeff[n-1] if n else 0))/((n+2)*(n+1)))
        return moment
    # depth = 1 + .23*t + .31*v ; v_low=.12+.03*t, v_high=.77-.19*t
    beta = D(".31")
    tilt = -(integral_weighted_derivative(1+beta*D(".12"),D(".23")+beta*D(".03"))
             -integral_weighted_derivative(1+beta*D(".77"),D(".23")-beta*D(".19")))/(2*beta*sigma)
    def window(t):
        return -xp(t)/sigma*mp.quadgl(lambda v:(1+D(".23")*t+beta*v)**-3,
                                      [D(".12")+D(".03")*t,D(".77")-D(".19")*t])
    direct_tilt = mp.quadgl(window,[lo,hi])
    assert abs(u_recovered-x(c))<D("2e-9") and abs(h_recovered-h_ref)<D("2e-9")
    assert max(residual,abs(cross_det),abs(tilt-direct_tilt))<D("1e-27")
    return {k:float(v) for k,v in dict(g=g,M=M,sigma=sigma,incidence_from_graded_probe=u_recovered,
        incidence_direct=x(c),weighted_kernel_from_two_probes=h_recovered,weighted_kernel_direct=h_ref,
        green_kernel=green(c,d),ordered_cross_minor=cross_det,original_integral_residual=residual,
        tilted_signed_profile_moment=tilt,tilted_quadrature_difference=abs(tilt-direct_tilt)).items()}


if __name__ == "__main__":
    control = json.loads(Path("benchmarks/frozen-cavity-attachment.json").read_text(),parse_float=D)["matched_continuum"]
    gamma = control["gamma"]
    configurations = {"unit_kernel": (ONE,ZERO,ONE),"matched_nonlocal_cavity_port":
                      (gamma*control["b"],gamma**2*control["m"],gamma**2*control["sigma"])}
    results = {}
    for name,params in configurations.items():
        start = perf_counter()
        results[name] = check(params)
        results[name]["verification_seconds"] = perf_counter()-start
    print(json.dumps(results,indent=2))
