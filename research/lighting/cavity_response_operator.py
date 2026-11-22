"""Reusable finite research operators for the ordinary 4 cm cavity. See cavity-response-study.md."""

import runpy
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import fft, linalg, sparse
from scipy.linalg import interpolative
from scipy.sparse.linalg import LinearOperator, eigsh, spsolve_triangular

BASE = runpy.run_path(
    Path(__file__).resolve().parents[2] / "scripts/check-finite-cavity.py"
)


@dataclass
class Chart:
    """Continuous tensor hats on a finite rectangle; distances are in metres."""

    box: tuple  # xmin, xmax, ymin, ymax in integer centimetres
    step: int
    moments: bool = True

    def __post_init__(self):
        self.axes = tuple(
            np.arange(a, b + 1, self.step) / 100
            for a, b in zip(self.box[::2], self.box[1::2])
        )
        assert all(v[-1] == b / 100 for v, b in zip(self.axes, self.box[1::2]))
        self.shape = tuple(len(v) for v in self.axes)
        self.xy = np.stack(np.meshgrid(*self.axes, indexing="ij"), axis=-1).reshape(
            -1, 2
        )
        if not self.moments:
            return
        factors = []
        for n in self.shape:
            diag = np.full(n, 4.0)
            diag[[0, -1]] = 2
            band = np.stack((diag, np.ones(n))) * (self.step / 600)
            chol = linalg.cholesky_banded(band, lower=True)
            factors.append(sparse.diags([chol[0], chol[1, :-1]], [0, -1]))
        self.L = sparse.kron(*factors, format="csr")
        self.LT = self.L.T.tocsr()

    def weighted(self, values):
        return self.LT @ values

    def values(self, weighted):
        return spsolve_triangular(self.LT, weighted, lower=False)

    def locate(self, x, axis):
        a = self.axes[axis]
        if np.any(x < a[0] - 1e-12) or np.any(x > a[-1] + 1e-12):
            raise ValueError("Query outside finite chart")
        t = np.clip((x - a[0]) * (100 / self.step), 0, len(a) - 1)
        i = np.minimum(t.astype(int), len(a) - 2)
        return i, t - i

    def point(self, field, x, y):
        if np.isscalar(x) and np.isscalar(y):
            a, b, c, d = self.box
            if not (
                a / 100 - 1e-14 <= x <= b / 100 + 1e-14
                and c / 100 - 1e-14 <= y <= d / 100 + 1e-14
            ):
                raise ValueError("Query outside finite chart")
            tx = max(0.0, min(self.shape[0] - 1.0, (100 * x - a) / self.step))
            ty = max(0.0, min(self.shape[1] - 1.0, (100 * y - c) / self.step))
            i, j = min(int(tx), self.shape[0] - 2), min(int(ty), self.shape[1] - 2)
            u, v = tx - i, ty - j
            return (1 - u) * ((1 - v) * field[i, j] + v * field[i, j + 1]) + u * (
                (1 - v) * field[i + 1, j] + v * field[i + 1, j + 1]
            )
        i, u = self.locate(np.asarray(x), 0)
        j, v = self.locate(np.asarray(y), 1)
        u, v = u[..., None], v[..., None]
        return (1 - u) * ((1 - v) * field[i, j] + v * field[i, j + 1]) + u * (
            (1 - v) * field[i + 1, j] + v * field[i + 1, j + 1]
        )

    def region(self, field, rect):
        if any(b <= a for a, b in zip(rect[::2], rect[1::2])):
            return np.zeros(field.shape[-1])
        weights, slices = [], []
        for axis, (a, b) in enumerate(zip(rect[::2], rect[1::2])):
            grid = self.axes[axis]
            h = self.step / 100
            lo, hi = (np.clip((t - grid[:-1]) / h, 0, 1) for t in (a, b))
            dr = h / 2 * (hi - lo) * (hi + lo)
            dl = h * (hi - lo) - dr
            vals = np.r_[dl, 0.0] + np.r_[0.0, dr]
            active = np.flatnonzero(vals)
            if not len(active):
                return np.zeros(field.shape[-1])
            sl = slice(active[0], active[-1] + 1)
            weights.append(vals[sl])
            slices.append(sl)
        return np.einsum("i,ijc,j->c", weights[0], field[tuple(slices)], weights[1])


class Exterior:
    """Positive separable minorant of the omitted finite-wall complement."""

    def __init__(self, wall, h):
        self.h = h
        self.boxes = []
        # Disjoint exterior rectangles, anchored only to the wall. A 1 cm
        # clearance also makes the centimetre chart safe at authored roundoff.
        for axis in range(2):
            a, b = wall.box[2 * axis : 2 * axis + 2]
            c, d = wall.box[2 - 2 * axis : 4 - 2 * axis]
            for t in range(c, d, 50):
                end = min(t + 50, d)
                for l, r in (
                    (a - 101, a - 51),
                    (a - 51, a - 1),
                    (b + 1, b + 51),
                    (b + 51, b + 101),
                ):
                    self.boxes.append((l, r, t, end) if axis == 0 else (t, end, l, r))

    def raw(self, xy):
        x, y = xy.T
        cols = []
        for a, b, c, d in self.boxes:
            # Minimum of the physical single-leg density on this entire cell
            # for this endpoint, times sqrt(area). No point sampling of flux.
            dx = np.maximum(abs(x - a / 100), abs(x - b / 100))
            dy = np.maximum(abs(y - c / 100), abs(y - d / 100))
            density = (self.h**2 / np.pi) / (self.h**2 + dx * dx + dy * dy) ** 2
            cols.append(np.sqrt((b - a) * (d - c)) / 100 * density)
        return np.column_stack(cols)


def coupling(a, b, h, exterior):
    # Evaluate each displacement once on this commensurate physical geometry.
    dx, dy = (np.rint(c.xy.T * 100).astype(int) for c in (a, b))
    bounds = np.maximum(
        abs(dx.min(axis=1) - dy.max(axis=1)), abs(dx.max(axis=1) - dy.min(axis=1))
    )
    table = BASE["bulk_values"](
        np.hypot(np.arange(bounds[0] + 1)[:, None], np.arange(bounds[1] + 1)) / 100, h
    )
    raw = table[abs(dx[0, :, None] - dy[0]), abs(dx[1, :, None] - dy[1])]
    correction = a.weighted(exterior.raw(a.xy)) @ b.weighted(exterior.raw(b.xy)).T
    return np.ascontiguousarray((b.LT @ (a.LT @ raw).T).T - correction)


class RadialPair:
    """Old-operator block oracle and FFT action on normalized hat coordinates."""

    def __init__(self, chart, h, exterior):
        self.chart = chart
        self.correction = chart.weighted(exterior.raw(chart.xy))
        nx, ny = chart.shape
        self.indices = np.arange(nx * ny)
        self.grid = np.indices(chart.shape).reshape(2, -1)
        self.table = BASE["bulk_values"](
            np.hypot(np.arange(nx)[:, None], np.arange(ny)) * chart.step / 100, h
        )
        self.shape = (fft.next_fast_len(2 * nx - 1), fft.next_fast_len(2 * ny - 1))
        ix, iy = [np.minimum(np.arange(n), n - np.arange(n)) for n in self.shape]
        self.symbol = fft.rfft2(
            self.table[np.minimum(ix, nx - 1)[:, None], np.minimum(iy, ny - 1)]
        )
        self.L = chart.L.tocsc()

    def support(self, ids):
        local = self.L[:, ids]
        support = np.unique(local.indices)
        return support, local[support].T.tocsr(), ids

    def block(self, left, right):
        i, A, ii = left
        j, B, jj = right
        x, y = self.grid
        raw = self.table[abs(x[i, None] - x[j]), abs(y[i, None] - y[j])]
        return np.ascontiguousarray(
            (B @ (A @ raw).T).T - self.correction[ii] @ self.correction[jj].T
        )

    def apply(self, x):
        a = (self.chart.L @ x).reshape(self.chart.shape)
        top = fft.irfft2(self.symbol * fft.rfft2(a, s=self.shape), s=self.shape)
        return self.chart.LT @ top[
            : a.shape[0], : a.shape[1]
        ].ravel() - self.correction @ (self.correction.T @ x)

    def linear(self):
        n = len(self.indices)
        return LinearOperator((n, n), matvec=self.apply, dtype=np.float64)


class Global:
    def __init__(self, pair, rank):
        B = pair.linear()
        s, self.U = eigsh(
            B,
            k=rank,
            which="LA",
            tol=1e-11,
            v0=np.random.default_rng(391).normal(size=B.shape[0]),
        )
        self.s = s

    def solve(self, q, b):
        return b + self.U @ ((q * self.s / (1 - q * self.s))[:, None] * (self.U.T @ b))

    @property
    def nbytes(self):
        return self.U.nbytes + self.s.nbytes


class Branch:
    """Recursive symmetric off-diagonal factors, dense at the near-field leaves."""

    def __init__(self, pair, ids, support, weight, leaf, tol, rng):
        self.n = len(ids)
        xy = pair.chart.xy[ids]
        if self.n <= leaf:
            self.diag = pair.block(support, support)
            return
        axis = np.ptp(xy, axis=0).argmax()
        order = np.argsort(xy[:, axis], kind="stable")
        # Keep complete coordinate lines on each side of the geometric cut.
        cut = xy[order[len(ids) // 2], axis]
        a, b = (
            np.flatnonzero(mask) for mask in (xy[:, axis] < cut, xy[:, axis] >= cut)
        )
        self.idx = (a, b)
        supports = [pair.support(ids[k]) for k in self.idx]
        self.children = tuple(
            Branch(pair, ids[k], support, weight[k], leaf, tol, rng)
            for k, support in zip(self.idx, supports)
        )
        cross = pair.block(*supports)
        u, s, v = interpolative.svd(cross, tol, rng=rng)
        left, right = u * np.sqrt(s), v * np.sqrt(s)
        # Two extra columns preserve both block actions on a constant spatial
        # field. They are geometry moments and apply to every subsequent drive.
        e, f = (weight[k] / np.linalg.norm(weight[k]) for k in (a, b))
        ef = cross @ f - left @ (right.T @ f)
        et = cross.T @ e - right @ (left.T @ e)
        self.uv = (
            np.column_stack((left, ef, e)),
            np.column_stack((right, f, et - (e @ ef) * f)),
        )

    def layout(self):
        if hasattr(self, "diag"):
            return [self.n], []
        leaves, ranks = zip(*(n.layout() for n in self.children))
        return leaves[0] + leaves[1], [self.uv[0].shape[1]] + ranks[0] + ranks[1]

    def storage(self):
        if hasattr(self, "diag"):
            return self.diag.nbytes
        return sum(x.nbytes for x in (*self.idx, *self.uv)) + sum(
            c.storage() for c in self.children
        )


class Inverse:
    def __init__(self, root, q):
        if hasattr(root, "diag"):
            self.chol = linalg.cholesky(np.eye(root.n) - q * root.diag, lower=True)
            return
        self.idx = root.idx
        self.children = tuple(Inverse(c, q) for c in root.children)
        self.z = tuple(c.apply(u) for c, u in zip(self.children, root.uv))
        u, v = root.uv
        r = u.shape[1]
        eye = np.eye(r) / q
        # R14 in the local off-diagonal span. C^-1-G is symmetric indefinite.
        moment = np.block([[-u.T @ self.z[0], eye], [eye, -v.T @ self.z[1]]])
        self.small = linalg.solve(moment, np.eye(2 * r), assume_a="sym")

    def apply(self, b):
        if hasattr(self, "chol"):
            return linalg.cho_solve((self.chol, True), b, check_finite=False)
        parts = [b[i] for i in self.idx]
        moment = np.vstack([z.T @ f for z, f in zip(self.z, parts)])
        correction = np.split(self.small @ moment, 2)
        out = np.empty_like(b)
        for i, c, f, z, m in zip(self.idx, self.children, parts, self.z, correction):
            out[i] = c.apply(f) + z @ m
        return out

    def compact(self):
        if hasattr(self, "chol"):
            self.chol = self.chol.astype(np.float32)
            return
        self.small = self.small.astype(np.float32)
        self.z = tuple(z.astype(np.float32) for z in self.z)
        for child in self.children:
            child.compact()

    def storage(self):
        if hasattr(self, "chol"):
            return self.chol.nbytes
        return (
            self.small.nbytes
            + sum(z.nbytes for z in self.z)
            + sum(c.storage() for c in self.children)
        )


class Hierarchy:
    def __init__(self, pair, gains, leaf=80, tol=3e-4, compact=False):
        ids = pair.indices
        root = Branch(
            pair,
            ids,
            pair.support(ids),
            pair.chart.weighted(np.ones(len(ids))),
            leaf,
            tol,
            np.random.default_rng(9421),
        )
        self.leaves, self.ranks = root.layout()
        self.bare_bytes = root.storage()
        self.factors = {q: Inverse(root, q) for q in gains}
        if compact:
            for factor in self.factors.values():
                factor.compact()
        self.indices_bytes = sum_indices(root)

    def solve(self, q, b):
        return self.factors[q].apply(b)

    @property
    def nbytes(self):
        return self.indices_bytes + sum(f.storage() for f in self.factors.values())


def sum_indices(root):
    if hasattr(root, "diag"):
        return 0
    return sum(i.nbytes for i in root.idx) + sum(sum_indices(c) for c in root.children)


class FullJoin:
    def __init__(self, frozen, paper, patch, h, gains, wall_rgb, exterior):
        self.cross = coupling(paper, patch, h, exterior)
        bare = coupling(patch, patch, h, exterior)
        self.lift = [q * frozen.solve(q, self.cross) for q in gains]
        self.returned = [
            rw * (bare + self.cross.T @ y) for rw, y in zip(wall_rgb, self.lift)
        ]
        self.wall_rgb = wall_rgb

    def update(self, base, incident, albedo):
        old, new = [], []
        for i, (Y, D, rw) in enumerate(zip(self.lift, self.returned, self.wall_rgb)):
            b = albedo * (incident[:, i] + rw * (self.cross.T @ base[:, i]))
            j = linalg.solve(np.eye(len(b)) - albedo * D, b, assume_a="sym")
            new.append(j)
            old.append(base[:, i] + Y @ j)
        return np.column_stack(old), np.column_stack(new)

    @property
    def nbytes(self):
        return sum(a.nbytes for a in [self.cross, *self.lift, *self.returned])


class Join:
    """Thin old/new coupling and a once-diagonalized full local reflector return."""

    def __init__(self, frozen, paper, patch, h, gains, wall_rgb, exterior):
        cross = coupling(paper, patch, h, exterior)
        # Only the 54x54 Gram is diagonalized. The tested relative cutoff is
        # well above the square root of binary64 epsilon. Verify the actual tail.
        eigen, vectors = linalg.eigh(cross.T @ cross)
        self.V = vectors[:, eigen > eigen[-1] * 1e-10].copy()
        self.U = cross @ self.V
        self.relative_frobenius_tail = float(
            np.linalg.norm(cross - self.U @ self.V.T) / np.linalg.norm(cross)
        )
        bare = coupling(patch, patch, h, exterior)
        self.lift = [q * frozen.solve(q, self.U) for q in gains]
        self.spectrum = []
        for rw, Y in zip(wall_rgb, self.lift):
            D = rw * (bare + self.V @ (self.U.T @ Y) @ self.V.T)
            self.spectrum.append(linalg.eigh((D + D.T) / 2))
        self.wall_rgb = wall_rgb

    def update(self, base, incident, albedo):
        incoming = incident + self.V @ (self.U.T @ base) * self.wall_rgb
        old, new = [], []
        for c, (s, V) in enumerate(self.spectrum):
            j = V @ ((V.T @ incoming[:, c]) * (albedo / (1 - albedo * s)))
            old.append(base[:, c] + self.lift[c] @ (self.V.T @ j))
            new.append(j)
        return np.column_stack(old), np.column_stack(new)

    @property
    def nbytes(self):
        return sum(v.nbytes for v in (self.U, self.V, *self.lift)) + sum(
            s.nbytes + v.nbytes for s, v in self.spectrum
        )


class WallLeg:
    """Cell-integrated Lambertian one-leg weights. Sources are finite 1 cm cells."""

    def __init__(self, wall, h):
        self.wall, self.h = wall, h
        a, b, c, d = wall.box
        self.shape = (b - a + 1, d - c + 1)
        self.fft_shape = tuple(fft.next_fast_len(2 * k) for k in self.shape)
        # Input sources at cell midpoints; outputs at integer-cm chart vertices.
        axes = [
            np.arange(n) - n * (np.arange(n) >= (n + 1) // 2) for n in self.fft_shape
        ]
        xx, yy = np.meshgrid(*axes, indexing="ij")

        def primitive(x, y):
            A, B = np.hypot(h, x), np.hypot(h, y)
            return (x / A * np.arctan(y / A) + y / B * np.arctan(x / B)) / (2 * np.pi)

        self.kernel = fft.rfft2(
            sum(
                i * j * primitive((xx + (i - 1) / 2) / 100, (yy + (j - 1) / 2) / 100)
                for i in (-1, 1)
                for j in (-1, 1)
            )
        )
        self.centers = tuple((np.arange(l, r) + 0.5) / 100 for l, r in ((a, b), (c, d)))

    def transfer(self, cells):
        return fft.irfft2(
            fft.rfft2(cells, s=self.fft_shape, axes=(0, 1)) * self.kernel[..., None],
            s=self.fft_shape,
            axes=(0, 1),
        )[: self.shape[0], : self.shape[1]]

    def extract(self, fine, chart):
        box, w = chart.box, self.wall.box
        return fine[
            box[0] - w[0] : box[1] - w[0] + 1 : chart.step,
            box[2] - w[2] : box[3] - w[2] + 1 : chart.step,
        ].reshape(-1, fine.shape[-1])


class WallMap:
    """Zero-padded convolution from one finite emitting patch to all wall vertices."""

    def __init__(self, chart, wall, h):
        self.chart = chart
        self.out = wall.shape
        stride = wall.step
        starts = np.array(chart.box[::2])
        ends = np.array(chart.box[1::2])
        assert all((ends - starts) % stride == 0)
        size = (ends - starts) // stride
        self.shape = tuple(fft.next_fast_len(n + m - 1) for n, m in zip(self.out, size))
        self.x, self.y = (
            (np.arange(m) + 0.5) * stride / 100 + s / 100 for s, m in zip(starts, size)
        )
        x, y = [
            ((np.arange(k) - k * (np.arange(k) >= n)) * stride + w - a) / 100
            for n, k, w, a in zip(self.out, self.shape, wall.box[::2], starts)
        ]
        edge = stride / 100

        def corner(x, y):
            A, B = np.hypot(h, x), np.hypot(h, y)
            return (x / A * np.arctan(y / A) + y / B * np.arctan(x / B)) / (2 * np.pi)

        weights = sum(
            i * j * corner(x[:, None] + (i - 1) * edge / 2, y + (j - 1) * edge / 2)
            for i in (-1, 1)
            for j in (-1, 1)
        )
        self.kernel = fft.rfft2(weights)

    def apply(self, nodes):
        cells = self.chart.point(nodes, self.x[:, None], self.y)
        # Vertex lines coincide with 2 cm cell boundaries on both physical charts.
        return fft.irfft2(
            fft.rfft2(cells, s=self.shape, axes=(0, 1)) * self.kernel[..., None],
            s=self.shape,
            axes=(0, 1),
        )[: self.out[0], : self.out[1]].copy()


@dataclass
class CompleteFields:
    paper: Chart
    wall: Chart
    paper_values: np.ndarray
    wall_return: np.ndarray
    wall_point: object
    wall_region: object

    def point(self, chart, x, y):
        if chart is self.paper:
            return chart.point(self.paper_values, x, y)
        if chart is self.wall:
            return self.wall_point(x, y) + chart.point(self.wall_return, x, y)
        raise ValueError("Unknown field chart")

    def region(self, chart, rectangle):
        if chart is self.paper:
            return chart.region(self.paper_values, rectangle)
        if chart is self.wall:
            return self.wall_region(rectangle) + chart.region(
                self.wall_return, rectangle
            )
        raise ValueError("Unknown field chart")


class FrozenCavity:
    """Source-independent RGB response to supplied wall incidence and paper emission.

    wall_incident is the finite-wall first leg evaluated on the paper hats.
    The source's direct wall function is added only at readout. The output
    wall array contains every return from the rear paper, on the full finite wall.
    """

    def __init__(self, paper, wall_map, factor, rp, rw, input_map):
        self.input_map, self.wall = input_map, input_map.wall
        self.paper, self.wall_map, self.factor = paper, wall_map, factor
        self.rp, self.rw = rp, rw

    def attach(self, patch):
        """Connect a clear, passive coplanar patch after the base has been frozen."""
        p = self.paper.box
        j = patch.box
        if min(p[1], j[1]) > max(p[0], j[0]) and min(p[3], j[3]) > max(p[2], j[2]):
            raise ValueError("Overlapping coplanar emitting charts")
        h = self.input_map.h
        return Join(
            self.factor,
            self.paper,
            patch,
            h,
            self.rp * self.rw,
            self.rw,
            Exterior(self.wall, h),
        )

    def from_wall_cells(
        self, cell_means, direct_point, direct_region, paper_emission=0.0
    ):
        """Apply both frozen legs to an independent finite wall supply.

        cell_means has shape (680,370,3) for this native wall. Direct accessors
        represent that same wall source at arbitrary points and rectangles.
        An optional independent paper drive supplies values on the paper hats.
        """
        cells = np.asarray(cell_means)
        if cells.shape != (self.input_map.shape[0] - 1, self.input_map.shape[1] - 1, 3):
            raise ValueError("Wall input must cover the finite RGB source chart")
        incidence = self.input_map.extract(self.input_map.transfer(cells), self.paper)
        _, _, p, w = self.settle(incidence, paper_emission)
        return CompleteFields(self.paper, self.wall, p, w, direct_point, direct_region)

    def balance(self, rhs):
        return np.column_stack(
            [
                self.factor.solve(q, rhs[:, c : c + 1])
                for c, q in enumerate(self.rp * self.rw)
            ]
        )

    def settle(self, wall_incident, paper_emission=0.0):
        rhs = self.paper.weighted(paper_emission + self.rp * wall_incident)
        balanced = self.balance(rhs)
        field = self.paper.values(balanced).reshape(*self.paper.shape, 3)
        return rhs, balanced, field, self.wall_map.apply(field) * self.rw


def save_cavity(file, frozen, h, wall):
    """Store numeric factors, both finite wall maps, and source-independent topology."""
    import json

    p, m, wm = frozen.paper, frozen.factor, frozen.wall_map
    data = dict(wall_kernel=wm.kernel, input_kernel=frozen.input_map.kernel)
    meta = dict(
        version=2,
        h=h,
        paper=[p.box, p.step],
        wall=[wall.box, wall.step],
        rp=frozen.rp.tolist(),
        rw=frozen.rw.tolist(),
        fft_shape=wm.shape,
        input_fft_shape=frozen.input_map.fft_shape,
    )
    if isinstance(m, Global):
        meta["type"] = "global"
        data.update(modes=m.U, eigenvalues=m.s)
    else:
        meta["type"] = "hierarchy"

        def write(node, key, channel):
            name = f"{key}_{channel}"
            if hasattr(node, "chol"):
                data[name + "_chol"] = node.chol
                return
            if channel == 0:
                data[key + "_a"], data[key + "_b"] = node.idx
            data[name + "_left"], data[name + "_right"] = node.z
            data[name + "_response"] = node.small
            for k, c in enumerate(node.children):
                write(c, key + str(k), channel)

        for ch, g in enumerate(frozen.rp * frozen.rw):
            write(m.factors[g], "n", ch)
    data["manifest"] = np.array(json.dumps(meta))
    np.savez_compressed(file, **data)


def load_cavity(file):
    import json

    with np.load(file, allow_pickle=False) as data:
        meta = json.loads(data["manifest"].item())
        if meta["version"] != 2:
            raise ValueError("Unsupported cavity factor version")
        p, w = Chart(*meta["paper"]), Chart(*meta["wall"], moments=False)
        rp, rw = np.array(meta["rp"]), np.array(meta["rw"])
        wm = object.__new__(WallMap)
        wm.chart, wm.out, wm.shape = p, w.shape, tuple(meta["fft_shape"])
        wm.x, wm.y = (
            (np.arange(a, b, w.step) + w.step / 2) / 100
            for a, b in zip(p.box[::2], p.box[1::2])
        )
        wm.kernel = data["wall_kernel"]
        if meta["type"] == "global":
            factor = object.__new__(Global)
            factor.U, factor.s = data["modes"], data["eigenvalues"]
        else:
            factor = object.__new__(Hierarchy)
            indices = {}

            def read(key, channel):
                name = f"{key}_{channel}"
                node = object.__new__(Inverse)
                if name + "_chol" in data:
                    node.chol = data[name + "_chol"]
                else:
                    if key not in indices:
                        indices[key] = data[key + "_a"], data[key + "_b"]
                    node.idx = indices[key]
                    node.z = data[name + "_left"], data[name + "_right"]
                    node.small = data[name + "_response"]
                    node.children = tuple(read(key + str(k), channel) for k in range(2))
                return node

            factor.factors = {g: read("n", c) for c, g in enumerate(rp * rw)}
            factor.indices_bytes = sum(
                a.nbytes for pair in indices.values() for a in pair
            )
        input_map = object.__new__(WallLeg)
        input_map.wall, input_map.h = w, meta["h"]
        input_map.shape = tuple(b - a + 1 for a, b in zip(w.box[::2], w.box[1::2]))
        input_map.fft_shape = tuple(meta["input_fft_shape"])
        input_map.centers = tuple(
            (np.arange(a, b) + 0.5) / 100 for a, b in zip(w.box[::2], w.box[1::2])
        )
        input_map.kernel = data["input_kernel"]
        return FrozenCavity(p, wm, factor, rp, rw, input_map)
