"""Continuous-ray identities. Verification integrates only a 1-D face radius.
From the repository root use uv run --with scipy python research/lighting/ray-port-identities.py
"""
import json
from math import atan, hypot, pi, sqrt, tanh
from pathlib import Path
import numpy as np
from scipy.integrate import quad


def native_control():
    record = json.loads(Path("benchmarks/frozen-cavity-attachment.json").read_text())["matched_scalar"]
    b = record["baseline_readout"]
    m = record["self_readout"]
    h, slope = .02, .005
    cosine = sqrt(1 - slope*slope)

    def depth(x):
        return h*cosine + (x-.25)*slope

    def image(x, y):
        return h*((x-.25)*cosine-h*slope)/depth(x), h*y/depth(x)

    projected_area = .08*h**3/(2*slope)*(depth(-.61)**-2-depth(-.53)**-2)
    vertices = [image(x,y) for x,y in [(-.61,.96),(-.53,.96),(-.53,1.04),(-.61,1.04)]]
    polygon_area = sum(x*v-u*y for (x,y),(u,v) in zip(vertices,vertices[1:]+vertices[:1]))/2
    assert abs(projected_area-polygon_area) < 2e-14
    cases = {}
    for gain in (0.,1e-7,2e-7):
        amplitude = gain*b/(1-gain*m)
        assert abs(amplitude-gain*(b+m*amplitude)) < 1e-19
        cases[str(gain)] = dict(wall_and_left_back_change=amplitude,
            right_back_change=1.05*amplitude,front_change=0.,
            projected_change=projected_area*amplitude)
    return dict(native_red_lamp_readout=b,self_readout=m,projected_area=projected_area,
                direct_projected_polygon_area=polygon_area,cases=cases,
                escape_mass_lower=.04**2/(.04**2+4.51**2+2.92**2),
                wall_to_J_mass_lower=.16**2*.04**2/(pi*(.04**2+4.21**2+2.23**2)**2))


def retracing_disk():
    # Circular terminal and diffuse circular wall both have unit radius.
    # Unit primary drive, rho_wall = 1/2, terminal throughput = 2/3.
    gap = radius = wall_radius = 1.
    q = 1/3
    c = 2*gap*radius
    d = c*sqrt(1-q)

    def view(s):
        t = s*s + gap*gap-radius*radius
        return .5*(1-t/hypot(t,c))

    def p_at(s):
        t = s*s + gap*gap-radius*radius
        return t+hypot(t,c)

    def primitive(p):
        return pi/2*(p-c*c/((1-q)*p) - q*q*c*c/((1-q)*d)*atan(p/d))

    analytic = primitive(p_at(wall_radius))-primitive(p_at(0))
    # Independent substitution-free area integral on the physical wall.
    region,err = quad(lambda s: 2*pi*s/(1-q*view(s)),0.,wall_radius,epsabs=1e-13)
    assert abs(analytic-region)<1e-13
    # At the axial observer with receiving gap equal to the disk gap and R=h=1,
    # w(s)K(s) dA -> 2*(p^2+4)^2/[(p^2+d^2)(p^2+2p-4)^2] dp.
    # Use the general rational expression below including the Jacobian.
    def rational_row(p):
        radius_sq=(p*p-c*c)/(2*p)-gap*gap+radius*radius
        return gap**2*(p*p+c*c)**2/(2*p*p*(p*p+d*d)*(gap*gap+radius_sq)**2)
    row,_ = quad(rational_row,p_at(0),p_at(wall_radius))
    direct,_ = quad(lambda s: 2*s*gap**2/(gap**2+s*s)**2/(1-q*view(s)),0.,wall_radius)
    assert abs(row-direct) < 1e-13
    return dict(physical_case=dict(gap=gap,radius=radius,wall_radius=wall_radius,wall_gain=.5,patch_gain=2/3),
                axis_wall=1/(1-q*view(0)),axis_patch=(2/3)/(1-q*view(0)),
                projected_integral=analytic,independent_wall_area=region,quad_estimate=err,
                axial_incident_row=row,independent_radial_incidence=direct,
                disk_half_cosine_moment=.5,disk_signed_first_moment=2/(3*pi))


def known_germ_control():
    # a=pi*R/4 < h makes t=artanh(u). These are Taylor operations on a
    # known scalar function of homothety. No optical field is fitted.
    radius = 1.25
    width = pi*radius/4
    degree = 220
    q = tanh(1.)
    t = np.zeros(degree+1)
    odd = np.arange(1,degree+1,2)
    t[odd] = 1/odd
    def mul(x,y):
        return np.convolve(x,y)[:degree+1]
    z = radius**2*mul(t,t)
    reciprocal = np.zeros_like(z)
    reciprocal[0] = 1
    for i in range(1,degree+1):
        reciprocal[i] = -z[1:i+1]@reciprocal[i-1::-1]
    camera = pi*radius**2*reciprocal
    numerator = z+mul(z,z)/3
    numerator[0] += 1
    leg = radius**2*mul(numerator,mul(reciprocal,mul(reciprocal,reciprocal)))
    evaluate = lambda coefficients: float(np.polynomial.polynomial.polyval(q,coefficients))
    exact_camera = pi*radius**2/(1+radius**2)
    exact_leg = (1-(1+radius**2)**-3)/3
    assert max(abs(evaluate(camera)-exact_camera),abs(evaluate(leg)-exact_leg))<3e-14
    max_bound = max(pi*radius**2/(1-width**2)**2,radius**2/(1-width**2)**4)
    return dict(disk_degree_used_for_arithmetic=degree,working_strip_width=width,
                camera=evaluate(camera),camera_radial_primitive=exact_camera,
                next_surface=evaluate(leg),next_surface_radial_primitive=exact_leg,
                exact_arithmetic_tail_upper=max_bound*q**(degree+1)/(1-q))


if __name__ == "__main__":
    print(json.dumps(dict(native=native_control(),disk=retracing_disk(),known_germ=known_germ_control()),indent=2))
