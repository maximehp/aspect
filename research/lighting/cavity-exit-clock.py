"""Native optical-clock tests. The confined field is a summand of the true field."""
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import fft
from scipy.integrate import quad
from scipy.special import k0, k1, roots_legendre, spherical_jn
from numpy.polynomial.legendre import legvander


h = .04
rp, rw = .92, .82
q = rp * rw
lo = np.array([-.61, .96])
width = np.array([1.72, 1.96])
point = np.array([-.609, 2.09])


def multiplier(lam):
    if np.isscalar(lam) and lam == 0:
        return 1.
    t = h * np.sqrt(lam)
    return t * k1(t)


def clock_difference(lam, nu):
    if lam == nu:
        return h*h*k0(h*np.sqrt(lam))/2
    return (multiplier(nu)-multiplier(lam))/(lam-nu)


def sine_fourier(order, length, start, k):
    def plane(wave):
        return length * np.exp(.5j*wave*length)*np.sinc(wave*length/(2*np.pi))
    freq = np.pi*order/length
    return np.exp(-1j*k*start)*(plane(freq-k)-plane(-freq-k))/(2j)


def port_test():
    modes = np.array([7, 9])
    freq = np.pi*modes/width
    lam = freq @ freq
    fourier = np.array([6.4, 8.7])
    nu = fourier @ fourier
    pos = lo+width
    legs = [sine_fourier(m, w, a, k) for m, w, a, k in zip(modes, width, lo, fourier)]
    currents = []
    for d in range(2):
        currents.extend([freq[d]*legs[1-d]*np.exp(-1j*fourier[d]*lo[d]),
                         -freq[d]*(-1)**int(modes[d])*legs[1-d]*np.exp(-1j*fourier[d]*pos[d])])
    via_sides = sum(currents)*clock_difference(lam, nu)
    free_minus_confined = (multiplier(nu)-multiplier(lam))*np.prod(legs)
    # Independent two-time integral using u=h^2/(4*total time) and the split fraction.
    def direct(n):
        def outer(u):
            duration = h*h/(4*u)
            split = quad(lambda v: np.exp(-duration*(v*lam+(1-v)*n)), 0., 1.,
                         epsabs=2.e-13)[0]
            return np.exp(-u)*duration*split
        return quad(outer, 0., np.inf, epsabs=2.e-14, epsrel=2.e-11)[0]
    for n in (nu, lam):
        assert abs(clock_difference(lam, n)-direct(n)) < 3.e-14
    assert abs(via_sides-free_minus_confined) < 1.e-15
    print("four-side amplitude", via_sides, "split-time weights", clock_difference(lam, nu),
          clock_difference(lam, lam))
    print("local potential test, required coupling on two diagonal modes",
          *[multiplier(v)**2/clock_difference(v,v)
            for v in (np.sum((np.pi/width)**2), lam)])


def confined_fields(count):
    n = np.arange(1, count+1)
    sign = (-1.)**n
    kx, ky = [np.pi*n/L for L in width]
    lam = kx[:,None]**2 + ky[None,:]**2
    m = multiplier(lam)
    dressed = rp*m/(1-q*m*m)
    cx = 2*(1-sign)/(np.pi*n)
    cy = cx
    # Coefficients of physical x on [lo[0],lo[0]+width[0]].
    horizontal = lo[0]*cx-2*width[0]*sign/(np.pi*n)
    xy = point-lo
    px, py = np.sin(kx*xy[0]), np.sin(ky*xy[1])
    # Numerical check of the one-dimensional camera primitive on its physical clip.
    # The y moment is an endpoint difference and the x weight uses the original tilt.
    z, weight = leggauss(144)
    x = -.57+.04*z
    depth = .02*np.sqrt(1-.005**2)+.005*(x-.25)
    camera_x = np.sin(kx[:,None]*(x-lo[0])) @ (.04*weight*(.02/depth)**3)
    camera_y = (np.cos(ky*(2.04-lo[1]))-np.cos(ky*(2.12-lo[1])))/ky
    values = []
    for source in (cx, horizontal):
        values.append([np.sum((source*px)*(dressed @ (cy*py))),
                       np.sum((source*camera_x)*(dressed @ (cy*camera_y)))])
    return np.array(values)


def true_wall_drives(x, y, bounds=((-3.4,3.4),(0.,3.7))):
    """Four physical wall edges, applied to 1 and horizontal coordinate."""
    unit, slope = np.zeros_like(x+y), np.zeros_like(x+y)
    for vertical, lower, upper, a, b in [(True,*bounds[0],*bounds[1]), (False,*bounds[1],*bounds[0])]:
        normal_x, tangent_x = (x, y) if vertical else (y, x)
        for wall_edge, normal in ((lower,-1), (upper,1)):
            distance = wall_edge-normal_x
            radius = np.hypot(h, distance)
            moment = (np.arctan((b-tangent_x)/radius)-np.arctan((a-tangent_x)/radius))/radius
            unit += distance*normal*moment/(2*np.pi)
            if vertical:
                slope -= h*h*normal*moment/(2*np.pi)
    return np.array([unit, x*unit+slope])


exterior_area = 6.8*3.7 - np.prod(width)


def drives_and_port(x, y):
    physical = true_wall_drives(x, y)
    under_paper = true_wall_drives(x, y, tuple(zip(lo, lo+width)))[0]
    port = (physical[0]-under_paper)/np.sqrt(exterior_area)
    return np.concatenate((physical, port[None,...]))


def physical_return(scattered, amplitude, mean, observed, direct_clip):
    """Independent original-kernel test of one complete return from the candidate."""
    step = .01
    ax = -3.4+step*(np.arange(680)+.5)
    ay = step*(np.arange(370)+.5)
    ix = np.flatnonzero((ax>lo[0]) & (ax<lo[0]+width[0]))
    iy = np.flatnonzero((ay>lo[1]) & (ay<lo[1]+width[1]))
    k = np.pi*np.arange(1,scattered.shape[1]+1)
    sx = np.sin((ax[ix,None]-lo[0])*k/width[0])
    sy = np.sin((ay[iy,None]-lo[1])*k/width[1])
    spatial = drives_and_port(ax[ix,None], ay[None,iy]) + sx @ scattered @ sy.T
    paper = rp*spatial[:2]+amplitude[:,None,None]*spatial[-1]
    shape = [fft.next_fast_len(2*n) for n in (len(ax),len(ay))]
    dx, dy = [step*np.minimum(np.arange(n),n-np.arange(n)) for n in shape]

    def density(x, y):
        return h*h/(np.pi*(h*h+x*x+y*y)**2)

    kernel = fft.rfft2(step**2*density(dx[:,None],dy[None,:]))
    whole = np.zeros((2,len(ax),len(ay)))
    whole[:,ix[:,None],iy] = paper
    reflected = rw*fft.irfft2(fft.rfft2(whole,s=shape,axes=(-2,-1))*kernel,
                              s=shape,axes=(-2,-1))[:,:len(ax),:len(ay)]
    exterior = np.ones((len(ax),len(ay)),dtype=bool)
    exterior[ix[:,None],iy] = False
    print("exterior reflected mean: original leg on 1 cm grid",
          np.mean(reflected[:,exterior],axis=1).tolist(), "circuit", mean.tolist())
    for x, y in ((-.73,2.15),(-3.1,.15)):
        wall_value = rw*step**2*np.sum(paper*density(ax[ix,None]-x,ay[None,iy]-y),axis=(1,2))
        print("exterior reflected wall", (x,y), wall_value.tolist())

    point_row = density(ax[:,None]-point[0], ay[None,:]-point[1])
    clip_row = np.zeros_like(point_row)
    z, w = roots_legendre(10)
    for x, wx in zip(-.57+.04*z,.04*w):
        weight = wx*(.02/(.02*np.sqrt(1-.005**2)+.005*(x-.25)))**3
        for y, wy in zip(2.08+.04*z,.04*w):
            clip_row += weight*wy*density(ax[:,None]-x,ay[None,:]-y)
    first = np.column_stack((true_wall_drives(*point), direct_clip))
    new = rp*first + rp*step**2*np.einsum("ijk,mjk->im",reflected,[point_row,clip_row])
    print("one original round trip plus direct minus candidate", (new-observed).tolist())


def full_first_leg(count=700, degree=500):
    # Interpolate only known elementary functions for scalar moment arithmetic.
    # The exact spatial record has a direct term and the full sine multiplier.
    z, w = roots_legendre(degree+1)
    x, y = (lo[:,None] + width[:,None]*(z+1)/2)
    source = drives_and_port(x[:,None], y[None,:])
    j = np.arange(degree+1)
    fit = (2*j[:,None]+1)*legvander(z, degree).T*(w/2)
    legendre = fit @ source @ fit.T
    n = np.arange(1,count+1)
    arguments = n[:,None]*np.pi/2
    phase = np.array([0.,1.,0.,-1.])[(n[:,None]+j[None,:])%4]
    sine = phase*spherical_jn(j[None,:], arguments)
    coeff = 4*sine @ legendre @ sine.T
    kx, ky = [np.pi*n/L for L in width]
    f = multiplier(kx[:,None]**2 + ky[None,:]**2)
    correction = coeff * (q*f*f/(1-q*f*f))
    px, py = [np.sin(k*(v-a)) for k, v, a in zip((kx,ky),point,lo)]
    hidden = drives_and_port(*point) + px @ correction @ py
    t, weight = roots_legendre(112)
    cx = -.57+.04*t
    cy = 2.08+.04*t
    wx = .04*weight*(.02/(.02*np.sqrt(1-.005**2)+.005*(cx-.25)))**3
    direct = wx @ drives_and_port(cx[:,None], cy[None,:]) @ (.04*weight)
    mx = np.sin(kx[:,None]*(cx-lo[0])) @ wx
    my = (np.cos(ky*(2.04-lo[1]))-np.cos(ky*(2.12-lo[1])))/ky
    observed = np.column_stack((hidden, direct + mx @ correction @ my))
    area = np.prod(width)
    identity = area/4 * (w @ (source*source[-1]) @ w)
    pairing = identity + area/4 * np.sum(correction*coeff[-1], axis=(1,2))
    baseline = rp*observed[:2]
    amplitude = q*rp*pairing[:2]/(1-q*pairing[-1])
    mean_model = baseline + amplitude[:,None]*observed[-1]
    mean_return_wall = rw*amplitude/(q*np.sqrt(exterior_area))
    print("exterior mean circuit, scalar return gain", q*pairing[-1],
          "paper/region", mean_model.tolist(), "wall reflected mean", mean_return_wall.tolist())
    physical_return(correction, amplitude, mean_return_wall, mean_model, direct[:2])
    return baseline


def repeated_exterior():
    # Each of two genuine adjacent squares sees the other in the physical 4 cm gap.
    mass = .02**2*h*h/(np.pi*(h*h+.042**2+.020**2)**2)
    gain = q*mass**2
    print("native return mass, loop gain, missed paper after one exception for unit/lamp",
          mass, gain, rp*mass*gain/(1-gain), .25*rp*mass*gain/(1-gain))


if __name__ == "__main__":
    port_test()
    start = perf_counter()
    fields = confined_fields(1300)
    print("confined point and projected integral, unit/horizontal", fields.tolist(),
          "seconds", perf_counter()-start)
    path = Path(__file__).resolve().parents[2] / "benchmarks/regular-probe-origin.json"
    old = json.loads(path.read_text())["original_equations"]["probes"]
    physical = np.array([[old[key]["hidden_outgoing"], old[key]["camera_outgoing"]]
                         for key in ("unit","horizontal")])
    print("original 1 cm reference minus confined field", (physical-fields).tolist())
    start = perf_counter()
    dressed = full_first_leg()
    print("true first leg and confined round trips", dressed.tolist(), "seconds", perf_counter()-start)
    print("original 1 cm reference minus dressed", (physical-dressed).tolist())
    repeated_exterior()
