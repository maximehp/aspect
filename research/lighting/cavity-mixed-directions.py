"""Offline check of the two-direction cavity reduction at the native 4 cm gap.

The 1 cm midpoint grid is the archived physical reference convention. No field
or coefficients are exported. Run with Python, NumPy and SciPy from any cwd.
"""
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy import fft
from scipy.integrate import quad
from scipy.sparse.linalg import LinearOperator, cg


def endpoint_check(h):
    paper = ((-.61, 1.11), (.96, 2.92))
    wall = ((-3.4, 3.4), (0., 3.7))
    x, y = (-.63, 2.08), (-.59, 2.11)
    errors = []
    for axis in (0, 1):
        d = x[1-axis] - y[1-axis]
        c = h*h + d*d

        def kernel(u):
            return h*h/(np.pi*(c + u*u)**2)

        def primitive(u):
            return h*h/(2*np.pi*c)*(u/(c+u*u) + np.arctan(u/np.sqrt(c))/np.sqrt(c))

        left_w, left_p = wall[axis][0], paper[axis][0]
        first = quad(lambda t: kernel(t-y[axis]), left_w, x[axis], epsabs=1e-12)[0]
        second = quad(lambda t: kernel(x[axis]-t), left_p, y[axis], epsabs=1e-12)[0]
        errors.append(abs(first+second-primitive(x[axis]-left_p)+primitive(left_w-y[axis])))
    return max(errors)


def solve(shape, right, act):
    size = right.size
    matrix = LinearOperator((size, size), matvec=lambda v: act(v.reshape(shape)).ravel(),
                            dtype=np.float64)
    value, status = cg(matrix, right.ravel(), rtol=6e-13, atol=0.)
    assert status == 0
    return value.reshape(shape)


def main():
    root = Path(__file__).resolve().parents[2]
    script = root / "research/lighting/attach-cavity-reference.py"
    spec = importlib.util.spec_from_file_location("attachment_readouts", script)
    attachment = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(attachment)
    step, h, rp, rw = .01, .04, .92, .82
    q = rp*rw
    xx = -3.4 + step*(.5 + np.arange(680))
    yy = step*(.5 + np.arange(370))
    x, y = np.meshgrid(xx, yy, indexing="ij")
    paper = (x > -.61) & (x < 1.11) & (y > .96) & (y < 2.92)
    patch = (x > -.81) & (x < -.65) & (y > 2.07) & (y < 2.23)
    shape = tuple(fft.next_fast_len(2*n) for n in x.shape)
    dx, dy = [step*np.minimum(np.arange(n), n-np.arange(n)) for n in shape]
    symbol = fft.rfft2(step**2*h*h/(np.pi*(h*h+dx[:, None]**2+dy**2)**2))

    def flight(field):
        full = fft.irfft2(symbol*fft.rfft2(field, s=shape), s=shape)
        return full[:len(xx), :len(yy)]

    def area_leg(p):
        field = np.zeros_like(x)
        field[paper] = p
        return flight(field)

    def additive(w):
        return w.mean(axis=0, keepdims=True) + w.mean(axis=1, keepdims=True) - w.mean()

    def mixed(w):
        return w-additive(w)

    one = np.ones_like(x)
    g = flight(one)[paper]
    full = solve(g.shape, rp*g, lambda p: p-q*flight(area_leg(p))[paper])
    restricted = solve(g.shape, rp*g, lambda p: p-q*flight(additive(area_leg(p)))[paper])
    w = one+rw*area_leg(full)
    w_add = one+rw*additive(area_leg(restricted))
    diff = w-w_add
    area = step**2
    # Independent wall variational identity for the physical weighted paper deficit.
    energy = area*(np.sum(diff**2)-q*np.sum(flight(diff)[paper]**2))
    paper_deficit = area*np.sum(g*(full-restricted))
    assert abs(paper_deficit-rp/q*energy) < 2e-10

    # Same mixed susceptibility in two different physical coordinate spaces.
    b = mixed(area_leg(g))
    mixed_wall = solve(x.shape, b, lambda v: v-q*mixed(area_leg(flight(mixed(v))[paper])))
    mixed_paper = solve(g.shape, g, lambda p: p-q*flight(mixed(area_leg(p)))[paper])
    m_wall = area*np.sum(b*mixed_wall)
    m_paper = area*np.sum(g*(mixed_paper-g))/q
    assert abs(m_wall-m_paper) < 2e-10

    coords = np.stack((x.ravel(), y.ravel()), axis=1)
    rows = attachment.readouts(coords, coords[paper.ravel()], coords[patch.ravel()],
                               area, area, area, h, rp, rw)
    def read(wall):
        return [float(rows[0][1] @ wall.ravel()), float(rows[4][1] @ wall.ravel()),
                float(flight(wall)[patch].mean())]
    physical, marginals = read(w), read(w_add)
    reference = json.loads((root / "benchmarks/regular-probe-origin.json").read_text())
    archived = reference["original_equations"]["probes"]["unit"]
    for got, key in zip(physical, ("hidden_outgoing", "camera_outgoing")):
        assert abs(got-archived[key]) < 2e-9
    endpoint_error = endpoint_check(h)
    assert endpoint_error < 1e-11 and m_wall > 0 and paper_deficit > 0
    print(json.dumps(dict(
        endpoint_absolute_error=endpoint_error, mixed_wall=m_wall, mixed_paper=m_paper,
        weighted_paper_deficit=paper_deficit, from_wall_energy=rp/q*energy,
        order=["hidden adjacent radiance", "common projected integral", "mean incidence on black patch"],
        physical=physical, additive=marginals,
    ), indent=2))


if __name__ == "__main__":
    main()
