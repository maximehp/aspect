"""Exact normal-coordinate displacement test on auxiliary frequencies only."""


import numpy as np
from scipy.signal import fftconvolve
from scipy.special import kv


def interval(lo, hi, d):
    return (
        (hi - lo) * np.exp(0.5j * (hi + lo) * d) * np.sinc((hi - lo) * d / (2 * np.pi))
    )


def first_moment(lo, hi, d):
    """Derivative with respect to the output frequency, d = input - output."""
    c, h = (lo + hi) / 2, (hi - lo) / 2
    t = h * d
    deriv = np.zeros_like(d)
    nonzero = np.abs(t) > 1e-6
    s = t[nonzero]
    deriv[nonzero] = (s * np.cos(s) - np.sin(s)) / s**2
    deriv[~nonzero] = -t[~nonzero] / 3 + t[~nonzero] ** 3 / 30
    return -2 * h * np.exp(1j * c * d) * (1j * c * np.sinc(t / np.pi) + h * deriv)


def fixture(nx=13, ny=9, degree=5):
    q = 0.7544
    gap = 0.8
    sx, sy = 0.54, 0.63
    u = sx * (np.arange(nx) - (nx - 1) / 2)
    v = sy * (np.arange(ny) - (ny - 1) / 2)
    x, y = np.meshgrid(u, v, indexing="ij")
    r = gap * np.hypot(x, y)
    m = np.ones_like(r)
    mp = np.zeros_like(r)
    mask = r > 0
    m[mask] = r[mask] * kv(1, r[mask])
    mp[mask] = -(gap**2) * x[mask] * kv(0, r[mask])
    weight = m * sx * sy / (2 * np.pi) ** 2
    D = q * m / (1 - q * m**2)
    Dprime = q * mp * (1 + q * m**2) / (1 - q * m**2) ** 2
    normal_lag = -np.arange(1 - nx, nx) * sx
    tangent_lag = -np.arange(1 - ny, ny) * sy

    class Footprint:
        def __init__(self, rect):
            self.rect = rect
            x0, x1, y0, y1 = rect
            along = interval(y0, y1, tangent_lag)
            self.kernel = interval(x0, x1, normal_lag)[:, None] * along
            self.derivative = first_moment(x0, x1, normal_lag)[:, None] * along

        def apply(self, field, derivative=False, transpose=False):
            kernel = self.derivative if derivative else self.kernel
            if transpose:
                return weight * fftconvolve(field, kernel[::-1, ::-1], mode="same")
            return fftconvolve(weight * field, kernel, mode="same")

        def edges(self):
            x0, x1, y0, y1 = self.rect
            for end, sign in ((x0, -1), (x1, 1)):
                for t, vt in enumerate(v):
                    left = 1j * sign * np.exp(-1j * x * end) * interval(y0, y1, vt - y)
                    right = np.zeros_like(left)
                    right[:, t] = weight[:, t] * np.exp(1j * u * end)
                    yield left, -1j * end * left, right

    p = Footprint((0.0, 2.4, -0.7, 0.9))
    w = Footprint((-0.45, 2.77, -1.1, 1.45))

    def A(f):
        pf = p.apply(f)
        return D * pf - q * w.apply(pf + p.apply(D * pf))

    def At(f):
        wf = w.apply(f, transpose=True)
        return p.apply(
            D * f - q * wf - q * D * p.apply(wf, transpose=True), transpose=True
        )

    def Aprime(f):
        pf = p.apply(f)
        return (
            Dprime * pf
            + D * p.apply(f, derivative=True)
            - q * w.apply(pf + p.apply(D * pf), derivative=True)
        )

    def generators():
        for l, lp, rh in p.edges():
            d = l + p.apply(D * l)
            yield (
                D * l - q * w.apply(d),
                Dprime * l + D * lp - q * w.apply(d, derivative=True),
                rh,
            )
            yield (
                -q * w.apply(l),
                -q * w.apply(l, derivative=True),
                p.apply(D * rh, transpose=True),
            )
        for l, lp, rh in w.edges():
            pr = p.apply(rh, transpose=True)
            yield -q * l, -q * lp, pr + p.apply(D * pr, transpose=True)

    traces = np.zeros(degree, complex)
    for l, lp, rh in generators():
        leftprime = [lp]
        right = [rh]
        for j in range(1, degree):
            leftprime.append(Aprime(l))
            l = A(l)
            right.append(At(right[-1]))
        for n in range(1, degree + 1):
            traces[n - 1] += sum(
                np.sum(leftprime[i] * right[n - 1 - i]) for i in range(n)
            )

    # Independent dense powers only for this small verification.
    eye = np.eye(nx * ny).reshape(nx * ny, nx, ny)
    dense = np.array([A(e).ravel() for e in eye]).T
    power = dense.copy()
    ref = []
    for j in range(degree):
        ref.append(np.trace(power))
        power = power @ dense
    error = np.max(np.abs(traces - ref))
    print(
        "Fourier dimensions",
        nx,
        ny,
        "powers",
        traces.real,
        "max dense difference",
        error,
    )
    assert error < 2e-11


if __name__ == "__main__":
    fixture()
