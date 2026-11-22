"""Independent 3D reference for the initially motionless capillary dumbbell.

Run with Python, NumPy and SciPy. Reflection symmetry allows one octant of
the periodic box to be advanced. The full box is reconstructed for observations.
"""
import json
import math

import numpy as np
from scipy import ndimage
from scipy.interpolate import CubicHermiteSpline, CubicSpline
from scipy.optimize import brentq


KAPPA = 0.1
THRESHOLD = 2.0
FIRST = np.array([1., -8., 0., 8., -1.]) / 12
SECOND = np.array([-1., 16., -30., 16., -1.]) / 12


def derivative_odd(f, axis, h):
    """Fourth-order derivative of an odd flux on a reflected interval."""
    flux = np.moveaxis(f, axis, 0)
    result = ndimage.correlate1d(flux, FIRST/h, axis=0, mode="mirror")
    # The default reflection is even. Flip the sign of each ghost flux.
    result[0] = (8*flux[1]-flux[2]) / (6*h)
    result[1] -= flux[1] / (6*h)
    result[-1] = -(8*flux[-2]-flux[-3]) / (6*h)
    result[-2] += flux[-2] / (6*h)
    return np.moveaxis(result, 0, axis)


def full_box(octant):
    """Periodic samples on [-pi,pi)^3, with the neck at the central node."""
    half = len(octant)-1
    indexes = np.abs(np.arange(-half, half))
    return octant[np.ix_(indexes, indexes, indexes)]


def topology(rho, threshold):
    wet = rho > threshold
    # No periodic boundary crossing is omitted by the bounded-box labeling.
    assert all(np.max(rho.take(0, axis=i)) < threshold for i in range(3))
    labels, count = ndimage.label(wet)
    count_diagonal = ndimage.label(wet, np.ones((3,3,3), dtype=bool))[1]
    assert count == count_diagonal
    cell = (2*math.pi/len(rho))**3
    masses = np.bincount(labels.ravel(), weights=rho.ravel(), minlength=count+1)*cell
    return count, masses


def observe(rho, time, h):
    box = full_box(rho)
    count, mass = topology(box, THRESHOLD)
    half = len(rho)-1
    # Even continuation at x=0 and x=pi fixes the endpoint derivatives.
    line = CubicSpline(h*np.arange(half+1), rho[:,0,0], bc_type="clamped")
    roots = line.solve(THRESHOLD, extrapolate=False)
    gap = 2*roots[0] if rho[0,0,0] < THRESHOLD and len(roots) >= 2 else 0.
    return dict(time=time, components=count, dense_masses=mass[1:].tolist(),
                mass_outside=float(mass[0]), total_mass=float(box.sum()*h**3),
                center=float(rho[0,0,0]), density_min=float(rho.min()),
                x_cut_max=float(rho[0].max()), far_face_max=float(max(
                    rho.take(-1,axis=i).max() for i in range(3))),
                axial_gap=float(gap))


def run(n, time_factor=1.):
    h = 2*math.pi/n
    axis = np.arange(n//2+1)*h
    x,y,z = np.meshgrid(axis,axis,axis,indexing="ij",sparse=True)
    s = 1-np.cos(x)
    initial = 2.003+.70*s-.40*s*s-.20*(2-np.cos(y)-np.cos(z))
    # Smooth irrotational data and a potential body force permit u=grad(phi).
    # phi_t = -|grad phi|²/2 - f'(rho) + kappa laplacian(rho).
    state = np.stack((initial, np.zeros_like(initial)))
    def rhs(fields):
        rho, phi = fields
        rate = np.zeros_like(fields)
        w = rho-2.
        rate[1] = -4*w*(w*w-1)
        for i in range(3):
            v = ndimage.correlate1d(phi, FIRST/h, axis=i, mode="mirror")
            rate[0] -= derivative_odd(rho*v,i,h)
            rate[1] += KAPPA*ndimage.correlate1d(rho, SECOND/h**2, axis=i, mode="mirror") - .5*v*v
        return rate
    snapshots = [observe(state[0],0.,h)]
    # Output lands exactly at t=.04, .08 and .12. Set dt proportional to h²
    # for the dispersive branch. Repeat a fixed grid with a smaller dt.
    block = max(4, math.ceil(.04/(time_factor*.18*h*h)))
    dt = .04/block
    crossing = None
    histories = []
    for step in range(1, 3*block+1):
        k1 = rhs(state)
        k2 = rhs(state+.5*dt*k1)
        k3 = rhs(state+.5*dt*k2)
        k4 = rhs(state+dt*k3)
        new = state+(dt/6)*(k1+2*k2+2*k3+k4)
        if state[0,0,0,0] > THRESHOLD >= new[0,0,0,0]:
            t0 = (step-1)*dt
            interp = CubicHermiteSpline([t0,step*dt],
                [state[0,0,0,0]-THRESHOLD,new[0,0,0,0]-THRESHOLD],
                [k1[0,0,0,0],rhs(new)[0,0,0,0]])
            assert crossing is None
            crossing = float(brentq(interp,t0,step*dt,xtol=1e-14))
        state = new
        rho = state[0]
        # One connected octant touches both transverse mirror planes. Its
        # reflected images form one full lobe per x sign; x=0 determines
        # whether those two images also meet. Check all committed RK steps.
        wet = rho > THRESHOLD
        assert ndimage.label(wet)[1] == 1 and wet[:,0,:].any() and wet[:,:,0].any()
        assert not any(wet.take(-1,axis=i).any() for i in range(3))
        count = 1 if wet[0].any() else 2
        if not histories or histories[-1][1] != count:
            histories.append([step*dt,count])
        if step % block == 0:
            q = observe(rho,step*dt,h)
            assert q["components"] == count
            snapshots.append(q)
    assert [c for _,c in histories] == [1,2] and crossing is not None
    assert [s["components"] for s in snapshots] == [1,1,2,2], snapshots
    initial_mass = 1.703*(2*math.pi)**3
    assert max(abs(q["total_mass"]-initial_mass) for q in snapshots) < 1e-10
    return dict(n=n, steps=3*block, crossing=crossing, history=histories, snapshots=snapshots)


if __name__ == "__main__":
    runs = [run(n) for n in (24,48,96)]
    temporal = run(48,.5)
    assert abs(temporal["crossing"]-runs[1]["crossing"]) < 2e-7
    for r in runs:
        print(json.dumps(r))
    print(json.dumps(dict(time_refined_n=48,crossing=temporal["crossing"])))
