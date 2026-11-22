"""Nonparallel diffuse equilibrium with both physical surface coordinates free."""

import json
import runpy
from functools import lru_cache
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import quad

gain = runpy.run_path(Path(__file__).with_name("check-composed-shadow.py"))["wedge_gain"]


def optical_kernel(x,r,y,s,angle):
    D = (x-y)**2 + r*r+s*s-2*r*s*np.cos(angle)
    return r*s*np.sin(angle)**2/(np.pi*D*D)


def hyperbolic_check(angle):
    x,r,y,s = .63,.79,-1.24,2.31
    z,w = x+1j*r,y+1j*s
    def chord(a,b):
        return 1+abs(a-b)**2/(2*a.imag*b.imag)
    raw = optical_kernel(x,r,y,s,angle)
    reduced = np.sin(angle)**2/(4*np.pi*(chord(z,w)-np.cos(angle))**2)
    transformed = [(.7*t-.23)/(.4*t+(1-.23*.4)/.7) for t in (z,w)]
    error = abs(chord(*transformed)-chord(z,w))
    assert error<2e-14 and abs(raw*r*s-reduced)<2e-15
    return dict(kernel=raw,dimensionless_radial_density=reduced,isometry_defect=error)


@lru_cache(maxsize=12000)
def radial_wave(tau,k,r):
    return float(mp.besselk(1j*tau,k*r).real)/np.sqrt(r)


def direct_radial(angle,k,r,s):
    d = np.sqrt((r-s)**2+2*r*s*(1-np.cos(angle)))
    return np.sin(angle)**2*r*s*(1+k*d)*np.exp(-k*d)/(2*d**3)


def check_mode(angle,tau,k,r,x,paper_rho,wall_rho):
    # Compare the tangential Fourier transform against the actual real-space
    # Lambertian law. The remaining independent integral uses physical distance s.
    s0 = .67*r
    integral = 2*quad(lambda a:optical_kernel(0.,r,a,s0,angle),0,np.inf,
                      weight='cos',wvar=k,epsabs=5e-13)[0]
    assert abs(integral-direct_radial(angle,k,r,s0))<2e-12
    with mp.workdps(30):
        base = float(mp.re(gain(angle,mp.mpf('-0.5'))))
        eigen = float(mp.re(gain(angle,mp.mpc(-.5,tau))))
    def term(logs):
        s = r*np.exp(logs)
        return s*direct_radial(angle,k,r,s)*radial_wave(tau,k,s)
    limit = max(8,np.log(60/(k*r)))
    observed = quad(term,-27.,limit,epsabs=1e-12,epsrel=2e-11,limit=250)[0]
    wave = radial_wave(tau,k,r)
    defect = abs(observed-eigen*wave)
    assert defect<3e-10
    # A nonnegative source on the floor. tau*|K_itau(v)| <= exp(-v).
    forcing = [1,0.75*tau*np.cos(k*x)]
    weights = [r**-.5,wave]
    u = np.zeros(3)
    v = np.zeros(3)
    for e,a,value in zip(forcing,(base,eigen),weights):
        solved = e/(1-paper_rho*wall_rho*a*a)
        u += solved*value
        v += wall_rho*a*solved*value
    assert min(*u,*v)>0
    return dict(angle=angle,tangential_frequency=k,order=tau,point=[x,r],
                constant_mode_gain=base,spatial_mode_gain=eigen,
                integrated_mode=observed,predicted_mode=eigen*wave,absolute_defect=defect,
                exact_law_floor_rgb=u.tolist(),exact_law_wall_rgb=v.tolist())


def main():
    a,b = np.array([.66,.60,.47]),np.array([.82,.77,.66])
    results = [check_mode(theta,tau,k,r,x,a,b) for theta in (.71,np.pi/2,2.12)
               for tau,k,r,x in ((.65,.8,.42,-.7),(1.4,2.7,.93,.36))]
    print(json.dumps(dict(geometry=[hyperbolic_check(t) for t in (.71,np.pi/2,2.12)],
                 input="r^-1/2 [1 + 0.75*tau*cos(k*x)*K_(i*tau)(k*r)] on floor only",
                 floor_reflectance=a.tolist(),wall_reflectance=b.tolist(),cases=results),
                 indent=2,allow_nan=False))


if __name__=="__main__":
    main()
