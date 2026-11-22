"""Recover a continuous return kernel by differentiating the scalar measurement.

Only two-by-two analytic propagation and fixed-order derivatives are used.
The native-coefficient case is the specified nonlocal reciprocal control.
Run at the repository root with NumPy.
"""
import json
from math import cos, sin, sqrt
from pathlib import Path
import numpy as np


def propagation(length, k):
    sine_over_k = sin(k*length)/k if k else length
    return np.array([[cos(k*length), sine_over_k],
                     [-k*k*sine_over_k, cos(k*length)]])


def read_two_probes(g, mean_gain, sigma, reflectance, positions):
    # A moving interval's endpoint derivative inserts a jump -sigma*amplitude*y
    # in y'. Store Taylor coefficients in two independent amplitudes up to (1,1).
    s,t = positions
    assert 0 < s < t < 1 and sigma > 0
    k = sqrt(sigma*reflectance)
    jet = np.zeros((2,2,2))
    jet[0,0] = [1.,0.]
    jet = jet@propagation(s,k).T
    jet[1,:,1] -= sigma*jet[0,:,0]
    jet = jet@propagation(t-s,k).T
    jet[:,1,1] -= sigma*jet[:,0,0]
    jet = jet@propagation(1-t,k).T
    numerator = -g*g*jet[:,:,1]
    denominator = sigma*jet[:,:,0]+mean_gain*jet[:,:,1]
    q00 = numerator[0,0]/denominator[0,0]
    qi = (numerator[1,0]-denominator[1,0]*q00)/denominator[0,0]
    qj = (numerator[0,1]-denominator[0,1]*q00)/denominator[0,0]
    qij = (numerator[1,1]-denominator[1,1]*q00-denominator[0,1]*qi-denominator[1,0]*qj)/denominator[0,0]
    reconstructed = qij/(2*sqrt(qi*qj))
    # Independent direct Green solution at constant background gain. The left
    # branch is Neumann, the right branch Dirichlet. The constant rank-one
    # term gives a scalar feedback on top of this Green kernel.
    phi_s,phi_t = cos(k*s)/cos(k),cos(k*t)/cos(k)
    avg_phi = sin(k)/(k*cos(k)) if k else 1.
    factor = 1-reflectance*mean_gain*avg_phi
    sine_row = sin(k*(1-t))/k if k else 1-t
    direct = sigma*phi_s*sine_row+mean_gain*phi_s*phi_t/factor
    exact_incidence = [g*phi_s/factor,g*phi_t/factor]
    direct_energy = g*g*reflectance*avg_phi/factor
    error = max(abs(reconstructed-direct),abs(q00-direct_energy),
                abs(sqrt(qi)-exact_incidence[0]),abs(sqrt(qj)-exact_incidence[1]))
    assert error < 1e-13
    return dict(background=reflectance,positions=positions,scalar_energy_increment=q00,
                incidence_from_first_derivatives=[sqrt(qi),sqrt(qj)],
                direct_incidence=exact_incidence,kernel_from_mixed_derivative=reconstructed,
                direct_kernel=direct,max_abs_difference=error)


if __name__=="__main__":
    bench = json.loads(Path("benchmarks/frozen-cavity-attachment.json").read_text())["matched_continuum"]
    gamma = bench["gamma"]
    controls = {"unit_volterra_gram":(1.,0.,1.),
                "matched_cavity_connector":(gamma*bench["b"],gamma**2*bench["m"],gamma**2*bench["sigma"])}
    print(json.dumps({key:[read_two_probes(*params,r,(.19,.73)) for r in (0.,.35,.70)]
                      for key,params in controls.items()},indent=2))
