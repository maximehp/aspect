"""Independent integral checks for water-study/continuum.md. No simulation state."""

from math import asin, cos, cosh, exp, expm1, fsum, isclose, log1p, pi, sin, sinh, sqrt, tanh


def integrate(f, lo, hi, panels=512):
    """Composite Simpson quadrature, used only for checking the formulas."""
    step = (hi - lo) / panels
    terms = ((4 if i % 2 else 2) * f(lo + i * step) for i in range(1, panels))
    return step / 3 * (f(lo) + f(hi) + fsum(terms))


def check(label, actual, expected, tolerance=5e-10):
    if not isclose(actual, expected, rel_tol=tolerance, abs_tol=tolerance):
        raise AssertionError(f"{label}: {actual:.14g} versus {expected:.14g}")
    print(f"{label:<42} {actual: .11g}  (difference {actual - expected:+.2g})")


# Unit density, surface tension and axial period. The initial radii are 1 and 2.
Q, s0, C = 1.5, 0.5, 2.0


def radii(s):
    return sqrt(2 * s), sqrt(2 * (s + Q))


def radial_mass(s):
    return pi * log1p(Q / s)


def surface_drop(s, delta):
    """U(s0) - U(s), with delta supplied accurately near the initial radius."""
    a, b = radii(s)
    a0, b0 = radii(s0)
    return 4 * pi * delta * (1 / (a0 + a) + 1 / (b0 + b))


def profile(q):
    return 1 - 2 * q / Q


def swirl_integrals(s):
    """Integrals of L^2/(s+q) and L^2/(s+q)^2 for the affine profile."""
    slope = -2 * C / Q
    offset = C - slope * s
    logarithm = log1p(Q / s)
    first = (slope**2 * Q * (2*s + Q) / 2
             + 2*slope*offset*Q + offset**2 * logarithm)
    second = (slope**2 * Q + 2*slope*offset*logarithm
              + offset**2 * (1/s - 1/(s + Q)))
    return first, second


def annulus_checks():
    swirl_energy = pi / 2 * swirl_integrals(s0)[0]
    axial_scale = sqrt(3 * swirl_energy / (pi * Q))
    a, b = radii(s0)

    def profile_at(r):
        return profile(r*r / 2 - s0)

    check("swirl energy from physical radius", integrate(
        lambda r: pi * C**2 * profile_at(r)**2 / r, a, b), swirl_energy)
    check("axial energy from physical radius", integrate(
        lambda r: pi * r * (axial_scale * profile_at(r))**2, a, b), swirl_energy)
    check("angular momentum of swirl", integrate(
        lambda r: 2*pi*r*C*profile_at(r), a, b), 0)
    check("linear momentum of axial shear", integrate(
        lambda r: 2*pi*r*axial_scale*profile_at(r), a, b), 0)

    s, speed = 0.28, -0.37
    a, b = radii(s)
    inertia_prime = pi * (1 / (s + Q) - 1 / s)
    swirl_prime = -pi / 2 * swirl_integrals(s)[1]
    surface_prime = 2*pi*(1/a + 1/b)
    acceleration = -(inertia_prime*speed**2 / 2 + swirl_prime + surface_prime) / radial_mass(s)

    def pressure_gradient(r):
        angular = C * profile(r*r/2 - s)
        return -acceleration/r + (speed**2 + angular**2)/r**3

    check("Euler pressure jump in physical radius",
          integrate(pressure_gradient, a, b, 2048), 1/a + 1/b)
    cuts = (a, a + 0.13*(b-a), a + 0.76*(b-a), b)
    check("pressure jump across three intervals", fsum(
        integrate(pressure_gradient, lo, hi) for lo, hi in zip(cuts, cuts[1:])), 1/a + 1/b)

    # A prescribed s(t) checks the kinematics independently of the radial force.
    q, rate = 0.31, 0.12
    def push(state, t0, t1):
        x, theta, z = state
        start_s = s0 + rate*t0
        label = x - start_s
        d = rate*(t1-t0)
        return (x+d, theta+C*profile(label)*log1p(d/x)/(2*rate),
                z+axial_scale*profile(label)*(t1-t0))

    start = (s0+q, 0.7, -0.2)
    final = push(push(start, 0, 0.37), 0.37, 1.14)
    direct = push(start, 0, 1.14)
    check("two composed maps vs one", max(abs(a-b) for a,b in zip(final,direct)), 0)
    check("angular advance vs time integral", final[1] - start[1], integrate(
        lambda t: C * profile(q) / (2*(s0+rate*t+q)), 0, 1.14))


def closure_checks():
    # Two changes of time-of-flight integration variable regularize opposite ends.
    def sine_integrand(x):
        if x == 0:
            return 0
        s = s0 * sin(x)**2
        a, b = radii(s)
        a0, b0 = radii(s0)
        slope = 4*pi*(1/(a+a0) + 1/(b+b0))
        return sin(x) * sqrt(2*s0*radial_mass(s)/slope)

    def exponential_integrand(v):
        if v == 0:
            a, b = radii(s0)
            return sqrt(2*s0*radial_mass(s0)/(2*pi*(1/a+1/b)))
        s = s0 * exp(-v*v)
        delta = -s0 * expm1(-v*v)
        return 2*v*s*sqrt(radial_mass(s)/(2*surface_drop(s,delta)))

    time_of_closure = integrate(exponential_integrand, 0, 12, 2048)
    check("axial-shear hole closure time", time_of_closure,
          integrate(sine_integrand, 0, pi/2, 16384), 3e-9)
    print(f"radial kinetic energy at closure           {surface_drop(0,s0): .11g}")


def gap_checks():
    # J(r)=1 within unit physical reach. Independently integrate over displacement shells.
    for h in (0, 0.2, 0.7, 1, 1.4):
        edge = min(h, 1.0)
        energy_shells = integrate(lambda r: 2*pi*r**3, 0, edge)
        energy_shells += integrate(lambda r: 4*pi*(r*r*h-r*h*h/2), edge, 1)
        energy = 2*pi*(2*edge/3 - edge**2/2 + edge**4/12)
        check(f"gap energy per area at h={h}", energy_shells, energy)
        traction = 2*pi*(1-edge)**2*(2+edge)/3
        check(f"gap attraction at h={h}", integrate(lambda r: 4*pi*r*(r-h), edge, 1),
              traction)

    # Independent exterior-only evaluation for two slabs of thickness 2.
    # Integrating H laterally gives B(d) = 2 pi integral_d^1 H(r) r dr.
    def faces(gap):
        return ((-2-gap/2, -1), (-gap/2, 1), (gap/2, -1), (2+gap/2, 1))

    def boundary_energy(planes):
        def pair(a, b):
            distance = min(abs(a[0] - b[0]), 1)
            kernel = integrate(lambda r: 2*pi*(1/3-r/2+r**3/6), distance, 1)
            return a[1]*b[1]*kernel
        return fsum(pair(a, b) for a in planes for b in planes)

    gap = 0.7
    exterior = faces(gap)
    at_contact = boundary_energy(faces(0))
    available = boundary_energy(exterior) - at_contact
    check("closed gap vs single slab exterior", at_contact,
          boundary_energy(((-2, -1), (2, 1))))
    cut = (-1.1, 1), (-1.1, -1)
    check("same slab with an artificial cut", boundary_energy(exterior+cut),
          boundary_energy(exterior))
    check("cohesive work from exterior only", available,
          2*pi*(2*gap/3-gap**2/2+gap**4/12))
    thickness, density = 2, 1
    relative_mass = density*thickness/2
    speed = sqrt(2 * available / relative_mass) / 2
    print(f"speed of each slab just before contact     {speed: .11g}")
    for restitution in (0, 0.4, 1):
        peak_impulse = density*(1+restitution)*speed*thickness
        check(f"left normal impulse at e={restitution}",
              -peak_impulse, density*thickness*(-restitution*speed-speed))
        check(f"right normal impulse at e={restitution}",
              peak_impulse, density*thickness*(restitution*speed+speed))
        check(f"kinetic energy loss at e={restitution}",
              available-relative_mass*(2*restitution*speed)**2/2,
              (1-restitution**2)*available)


def tangent_checks():
    radius, reach = 1.0, 0.5
    distance = 2*radius
    # On the right sphere, the field of the left is the overlap with a reach ball.
    def surface_force(w):
        overlap = (pi * (radius+reach-w)**2
                   * (w*w+2*w*(radius+reach)-3*(radius-reach)**2) / (12*w))
        normal_z = (w*w-distance**2-radius**2) / (2*distance*radius)
        area_density = 2*pi*radius*w/distance
        return -2*overlap*normal_z*area_density

    closed_force = pi**2/6 * (3*radius*reach**4 - 6*reach**5/5 + reach**7/(70*radius**2))
    check("attraction of spheres at tangency",
          integrate(surface_force, distance-radius, radius+reach), closed_force)
    # An unchecked straight translation creates two intersecting spherical caps.
    speed, elapsed = 0.7, 0.03
    cap = speed*elapsed
    check("overlap of translating tangent spheres",
          2*integrate(lambda z: pi*(radius**2-z**2), radius-cap, radius),
          2*pi*radius*cap**2 - 2*pi*cap**3/3)


def ellipse_constants(curvature_x, curvature_y, mobility):
    """Principal axes are ordered. Integrals and inversion are checker arithmetic."""
    def orientation(ratio):
        def weight(angle):
            return sqrt(ratio*cos(angle)**2 + sin(angle)**2)
        norm = 4*integrate(weight, 0, pi/2)
        share = 4*integrate(lambda t: ratio*cos(t)**2/weight(t), 0, pi/2)/norm
        return share, norm

    lo, hi = 1.0, curvature_x/curvature_y
    for _ in range(48):
        ratio = (lo+hi)/2
        share, _ = orientation(ratio)
        if ratio*(1+share)/(2-share) < curvature_x/curvature_y:
            lo = ratio
        else:
            hi = ratio
    share, norm = orientation((lo+hi)/2)
    ax, ay = curvature_x/(1+share), curvature_y/(2-share)
    return ax, ay, 8/(3*mobility*norm*sqrt(ay))


def direct_half_laplacian(ax, ay, x, y, approach, panels):
    """Plane singular integral of (approach - ax*x^2 - ay*y^2)_+^(3/2)."""
    c = approach - ax*x*x - ay*y*y
    center = max(c, 0)**1.5

    def paired_rays(angle):
        nx, ny = cos(angle), sin(angle)
        a = ax*nx**2 + ay*ny**2
        b = ax*x*nx + ay*y*ny
        disc = b*b+a*c
        if disc <= 0:
            return 0.0
        root = sqrt(disc)
        # The positive endpoints of the two rays through the support ellipse.
        cuts = sorted({0.0, abs((root+b)/a), abs((root-b)/a)})
        def radial(s):
            if s < 2e-5 and c > 0:
                return 3*a*sqrt(c) - 3*b*b/sqrt(c)
            if s == 0:
                return 0.0
            left = max(0, c-a*s*s+2*b*s)**1.5
            right = max(0, c-a*s*s-2*b*s)**1.5
            return (2*center-left-right)/(s*s)

        total = 2*center/cuts[-1]  # Analytic tail outside the ellipse.
        for lo, hi in zip(cuts, cuts[1:]):
            def smooth(t):
                return radial(lo+(hi-lo)*sin(t)**2)*(hi-lo)*sin(2*t)
            total += integrate(smooth, 0, pi/2, panels)
        return total

    return integrate(paired_rays, 0, pi, panels*4)/(2*pi)


def growing_contact_checks():
    hx, hy = 3.0, 0.7
    mobility = 1/1.3 + 1/0.8
    ax, ay, coefficient = ellipse_constants(hx, hy, mobility)
    h = 0.3
    for fx, fy in ((0, 0), (0.71, -0.39), (1.11, 0.22)):
        x, y = fx*sqrt(h/ax), fy*sqrt(h/ay)
        coarse, fine = (direct_half_laplacian(ax, ay, x, y, h, n) for n in (48, 96))
        check(f"plane kernel refinement at ({fx},{fy})", fine, coarse, 2e-6)
        gap = hx*x*x + hy*y*y - h + mobility*coefficient*fine
        if fx*fx + fy*fy < 1:
            check(f"elliptic contact gap at ({fx},{fy})", gap, 0, 3e-8)
        elif gap > 0:
            print(f"positive gap outside ellipse               {gap: .11g}")
        else:
            raise AssertionError(f"negative exterior gap: {gap}")
    speed = 0.7
    axes_product = sqrt(ax*ay)
    def impulse(t):
        return pi*coefficient*speed*(speed*t)**1.5/axes_product
    # Integrate local pressure in elliptic polar coordinates, r=sqrt(h)*sin(t).
    force = 2*pi/axes_product*integrate(
        lambda t: 0.75*coefficient*speed**2*sqrt(h)*sin(t), 0, pi/2)
    time, dt = h/speed, 2e-6
    check("ellipse force vs impulse derivative", force, (impulse(time+dt)-impulse(time-dt))/(2*dt))

    # The symmetric two-liquid limit recovers the circular Wagner solution on each side.
    radius, per_side_speed, density = 1.4, 0.6, 1.1
    circle_ax, _, circle_coeff = ellipse_constants(1/radius, 1/radius, 2/density)
    early_time = 0.002
    advance = 2*per_side_speed*early_time
    contact_radius = sqrt(advance/circle_ax)
    check("spherical contact radius", contact_radius, sqrt(3*radius*per_side_speed*early_time))
    check("spherical pressure impulse per body",
          pi*circle_coeff*2*per_side_speed*advance**1.5/circle_ax,
          4*density*per_side_speed*contact_radius**3/3)

    # Displacement and velocity inherited at a split time reconstruct the same solution.
    q, split, end = 0.08, 0.24, 0.53
    entry = q/speed
    def integrate_pressure(t0, t1, weighted):
        def regular(u):
            t = entry+u*u
            return 1.5*coefficient*speed**1.5*((t1-t) if weighted else 1)
        return integrate(regular, sqrt(max(0,t0-entry)), sqrt(max(0,t1-entry)))
    first_s = integrate_pressure(0, split, True)
    first_j = integrate_pressure(0, split, False)
    resumed = first_s + (end-split)*first_j + integrate_pressure(split, end, True)
    check("contact history across a time split", resumed, coefficient*(speed*end-q)**1.5)

    # Verify the radial Abel law by integrating exterior normal displacement up to arrival.
    for power in (2, 4, 6):
        averaged = integrate(lambda t: sin(t)**(power+1), 0, pi/2)
        def displaced(t):
            weight = (1-2*t/pi)*cos(t)+2*sin(t)/pi
            return weight*averaged*power*sin(t)**(power-1)
        check(f"surface meets rim for r^{power} gap", integrate(displaced, 0, pi/2), 1)

    # At t=1/2, h=t-t^2/2 is increasing. The tensile and compressive loads cancel.
    h, rate, accel = 3/8, 1/2, -1
    def pressure_area(t):
        return (1.5*pi*coefficient*sqrt(h)/axes_product * sin(t)
                * (rate**2+2*h*accel*cos(t)**2))
    check("net load despite tensile center", integrate(pressure_area, 0, pi/2), 0, 2e-10)
    check("fraction of attached area in tension", (h+rate**2/(2*accel))/h, 2/3)


def release_checks():
    """Integrate the inverse plane operator directly along rays from the probe."""
    deficit, curvature = 0.8, 1.7
    a = sqrt(deficit/(2*curvature))
    strength = 8*curvature/pi
    for fraction in (0.0, 0.7, 1.0, 1.15, 1.8):
        r = fraction*a

        def ray(theta):
            mid = r*cos(theta)
            half_squared = a*a-(r*sin(theta))**2
            if half_squared <= 0:
                return 0
            half = sqrt(half_squared)
            lo, hi = max(0, mid-half), mid+half
            if hi <= lo:
                return 0
            def density(t):
                s = lo+(hi-lo)*sin(t)**2
                return sqrt(max(0, half_squared-(s-mid)**2))*(hi-lo)*sin(2*t)
            return integrate(density, 0, pi/2, 80)

        # Rays point towards the axis at angle zero, with reflection in that axis.
        angle_limit = pi if r <= a else asin(a/r)
        correction = strength/pi * integrate(ray, 0, angle_limit, 360)
        pressure = curvature*r*r-deficit+correction
        if fraction <= 1:
            check(f"release pressure at r/a={fraction}", pressure, 0, 3e-8)
        elif pressure > 0:
            print(f"compressive pressure at r/a={fraction:<4}          {pressure: .11g}")
        else:
            raise AssertionError(f"negative pressure outside release disk: {pressure}")

    # For a linearly rising deficit integrate acceleration through successive release times.
    beta, rate, time = 1.6, 0.9, 0.61
    alpha = rate/(2*curvature)
    gap_scale = 32*beta*curvature*sqrt(alpha)/(15*pi)
    def gap_from_history(r, panels=256):
        onset = r*r/alpha
        if onset >= time:
            return 0.0
        # Substitute t = onset + u^2 at the square-root edge.
        return integrate(lambda u: 2*beta*strength*sqrt(alpha)*u*u*(time-onset-u*u),
                         0, sqrt(time-onset), panels)
    radius = sqrt(alpha*time)
    check("opening history quadrature refinement", gap_from_history(0, 256),
          gap_from_history(0, 512))
    for fraction in (0, 0.6, 1.12):
        r = fraction*radius
        check(f"opening gap at r/a(t)={fraction}", gap_from_history(r),
              gap_scale*max(0, time-r*r/alpha)**2.5)
    check("finite-time volume of the opened gap",
          integrate(lambda r: 2*pi*r*gap_from_history(r), 0, radius),
          64*beta*curvature*alpha**1.5*time**3.5/105)


def depth_checks():
    thickness = 1.3
    for k in (0.0, 0.2, 1.7):
        def propagate(value, slope, d):
            if k == 0:
                return value+d*slope, slope
            return (cosh(k*d)*value+sinh(k*d)*slope/k,
                    k*sinh(k*d)*value+cosh(k*d)*slope)
        rigid = k*tanh(k*thickness)
        free = k/tanh(k*thickness) if k else 1/thickness
        for name, admittance in (("rigid", rigid), ("free", free)):
            state = (1, -admittance)
            for d in (0.31, 0.72, 0.27):
                state = propagate(*state, d)
            single = propagate(1, -admittance, thickness)
            check(f"{name} backing residual, k={k}", state[1 if name == "rigid" else 0], 0)
            check(f"{name} depth cut invariance, k={k}",
                  max(abs(a-b) for a,b in zip(single, state)), 0)


if __name__ == "__main__":
    annulus_checks()
    closure_checks()
    gap_checks()
    tangent_checks()
    growing_contact_checks()
    release_checks()
    depth_checks()
