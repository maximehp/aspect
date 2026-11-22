"""Independent spatial Gaussian integration of the physical exterior surface equations.
Only this verifier creates surface nodes. The research expression uses analytic moments.
"""

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.sparse.linalg import LinearOperator, cg


def grid(bounds, order):
    z, w = leggauss(order)
    axes = [((b + a + (b - a) * z) / 2, (b - a) * w / 2) for a, b in bounds]
    pts = np.array(np.meshgrid(*(i[0] for i in axes), indexing="ij")).reshape(2, -1).T
    return pts, np.outer(axes[0][1], axes[1][1]).ravel()


class PhysicalExterior:
    def __init__(self, group, order):
        self.g = group
        # The physical source horizons alone determine the changes of support.
        limits = [
            sorted({float(v) for s in group.faces for v in s["xb"][k]})
            for k in range(2)
        ]
        self.X = []
        weights = []
        for a, b in zip(limits[0], limits[0][1:]):
            for c, d in zip(limits[1], limits[1][1:]):
                if not any(
                    all(
                        float(l) <= v <= float(r)
                        for v, (l, r) in zip(((a + b) / 2, (c + d) / 2), s["xb"])
                    )
                    for s in group.faces
                ):
                    continue
                points, w = grid([(a, b), (c, d)], order)
                self.X.extend(points)
                weights.extend(w)
        self.X = np.array(self.X)
        self.wx = np.array(weights)
        self.Y = []
        yw = []
        self.indices = []
        for i, s in enumerate(group.faces):
            p, w = grid([(float(a), float(b)) for a, b in s["yb"]], order)
            self.Y.extend(p)
            yw.extend(w)
            self.indices.extend([i] * len(w))
        self.Y = np.array(self.Y)
        self.wy = np.array(yw)
        self.indices = np.array(self.indices)
        self.K = self.kernel(self.X, self.Y, self.indices)
        self.wxroot = np.sqrt(self.wx)
        self.wyroot = np.sqrt(self.wy)
        self.A = self.wxroot[:, None] * self.K * self.wyroot[None, :]
        self.Xsource = np.zeros((len(self.X), 3))
        lamp = np.array(group.lamp, dtype=float)
        scale = float(group.scale)
        if group.Xlamp == "clear":
            self.Xsource = (
                (
                    lamp[0]
                    / (
                        scale**2
                        * (lamp[0] ** 2 + np.sum((self.X - lamp[1:]) ** 2, axis=1))
                        ** 1.5
                    )
                )[:, None]
                * np.array(group.rho, dtype=float)
                * np.array(group.intensity, dtype=float)
            )
        self.Ysource = np.zeros((len(self.Y), 3))
        self.Yrho = self.Ysource.copy()
        for i, s in enumerate(group.faces):
            take = self.indices == i
            uv = self.Y[take]
            t = s["trace"]
            p = np.zeros((len(uv), 3))
            p[:, s["dims"]] = uv
            p[:, s["axis"]] = float(s["d"])
            self.Yrho[take] = np.array(t["color"])
            if t["lamp"] == "clear":
                self.Ysource[take] = (
                    (
                        s["sign"]
                        * (lamp[s["axis"]] - float(s["d"]))
                        / scale**2
                        / np.linalg.norm(p - lamp, axis=1) ** 3
                    )[:, None]
                    * self.Yrho[take]
                    * np.array(group.intensity, dtype=float)
                )
            local = (
                p * scale
                + np.array(group.c, dtype=float)
                - np.array(t["center"], dtype=float)
            ) @ np.array(group.frame, dtype=float)
            for term in t["emission"]:
                self.Ysource[take] += (
                    np.prod(local ** term["powers"], axis=1)[:, None] * term["rgb"]
                )

    def kernel(self, x, y, ix):
        result = np.zeros((len(x), len(y)))
        for i, s in enumerate(self.g.faces):
            sel = ix == i
            p = y[sel]
            pos = np.zeros((len(p), 3))
            pos[:, s["dims"]] = p
            pos[:, s["axis"]] = float(s["d"])
            h = (
                (x[:, s["axis"] - 1] - float(s["d"])) * s["sign"]
                if s["axis"]
                else np.full(len(x), -s["sign"] * float(s["d"]))
            )
            denom = pos[:, 0] ** 2 + sum(
                (x[:, j, None] - pos[:, j + 1]) ** 2 for j in range(2)
            )
            result[:, sel] = np.maximum(h, 0)[:, None] * pos[:, 0] / (np.pi * denom**2)
        return result

    def injected(self, delta, k):
        face, point = delta
        pos = (
            np.array(self.g.local(point), dtype=float) - np.array(self.g.c, dtype=float)
        ) / float(self.g.scale)
        if face is None:
            return np.zeros(len(self.X)), self.Yrho[:, k] * self.kernel(
                pos[None, 1:], self.Y, self.indices
            )[0]
        uv = pos[None, self.g.faces[face]["dims"]]
        return float(self.g.rho[k]) * self.kernel(self.X, uv, np.array([face]))[
            :, 0
        ], np.zeros(len(self.Y))

    def solve(self, k, delta=None):
        rho = float(self.g.rho[k])
        ry = self.Yrho[:, k]
        A = self.A
        x, y = (
            (self.Xsource[:, k], self.Ysource[:, k])
            if delta is None
            else self.injected(delta, k)
        )
        rhs = ry * (A.T @ (self.wxroot * x)) + self.wyroot * y
        # Symmetric in the cosine area measure after albedo scaling.
        root = np.sqrt(ry)
        active = root > 0
        state = np.zeros(len(ry))
        if active.any():

            def action(v):
                tmp = np.zeros(len(ry))
                tmp[active] = root[active] * v
                return v - rho * root[active] * (A.T @ (A @ tmp))[active]

            # Zero-albedo emitters can still illuminate the other members.
            state[~active] = rhs[~active]
            rhs = rhs + rho * ry * (A.T @ (A @ state))
            sym = LinearOperator((sum(active), sum(active)), matvec=action, dtype=float)
            v, code = cg(sym, rhs[active] / root[active], rtol=2e-13, atol=1e-20)
            if code:
                raise ArithmeticError("Independent area solve failed")
            state[active] = v * root[active]
        else:
            state = rhs
        return state / self.wyroot

    def at(self, p, k, state, face=None, delta=None):
        pos = (
            np.array(self.g.local(p), dtype=float) - np.array(self.g.c, dtype=float)
        ) / float(self.g.scale)
        rho = float(self.g.rho[k])
        xi = self.Xsource[:, k] if delta is None else self.injected(delta, k)[0]
        if face is None:
            value = rho * (
                self.kernel(pos[None, 1:], self.Y, self.indices)[0] @ (self.wy * state)
            )
        else:
            f = self.g.faces[face]
            xr = xi + rho * (self.K @ (self.wy * state))
            value = f["trace"]["color"][k] * (
                self.kernel(self.X, pos[None, f["dims"]], np.array([face]))[:, 0]
                @ (self.wx * xr)
            )
        if delta is not None:
            j, q = delta
            other = (
                np.array(self.g.local(q), dtype=float) - np.array(self.g.c, dtype=float)
            ) / float(self.g.scale)
            if face is None and j is not None:
                value += (
                    rho
                    * self.kernel(
                        pos[None, 1:],
                        other[None, self.g.faces[j]["dims"]],
                        np.array([j]),
                    )[0, 0]
                )
            if face is not None and j is None:
                value += (
                    f["trace"]["color"][k]
                    * self.kernel(
                        other[None, 1:], pos[None, f["dims"]], np.array([face])
                    )[0, 0]
                )
            value /= float(self.g.scale**2)
        return float(value)
