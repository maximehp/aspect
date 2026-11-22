"""Several independently mounted matte planes sharing a frozen affine native-cavity response."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product
from math import prod

import numpy as np

from .native_affine_handoff import Plane
from .tilted_polygon_exchange import dot, sub


def bounds(panel):
    vertices = [panel.face.plane.world(t) for pg, _ in panel.face.cells for t in pg]
    return tuple(
        (min(p[j] for p in vertices), max(p[j] for p in vertices)) for j in range(3)
    ), vertices


def separated(first, second, W):
    a, A = bounds(first)
    b, B = bounds(second)
    # Both fronts face away from the other polygon. Back faces are black.
    for panel, verts in ((first, B), (second, A)):
        pose = panel.face.plane
        if any(dot(pose.n, sub(v, pose.origin)) <= 0 for v in verts):
            raise ValueError("A new face can illuminate another face directly")
    dz = max(abs(a[2][0] - b[2][1]), abs(a[2][1] - b[2][0]))
    for (l, r), (u, v), (left, right) in zip(a[:2], b[:2], W):
        gap = max(l - v, u - r)
        extent = max(abs(z - w) for z in (l, r, u, v) for w in (left, right))
        if gap > dz * extent / min(a[2][0], b[2][0]):
            return
    raise ValueError("The two wall-to-reflector bundles lack a separation certificate")


def profile(row, wall, w):
    return row[0] + sum(
        float(k) * float((2 * x - a - b) / (b - a))
        for k, (a, b), x in zip(row[1:], wall, w)
    )


@dataclass(frozen=True)
class Prepared:
    panel: object
    exact: tuple
    vector: np.ndarray
    emission_mass: np.ndarray

    @classmethod
    def compile(cls, panel):
        old = panel.face.old
        W = old.old.g.W
        pose = panel.face.plane
        row = (pose.f(old.center), *(-n * (b - a) / 2 for n, (a, b) in zip(pose.n, W)))
        areas = np.array([float(pose.mass(pg, 1)) for pg, _ in panel.face.cells])
        return cls(panel, row, np.array(row, float), areas)

    def input(self, rate, base, gain, j, emission=0.0):
        panel = self.panel
        face = panel.face
        first, lam = panel.coefficients(rate, base, gain, j)
        inv = 1 / (1 - gain * panel.materials * panel.fractions[j])
        return first + face.alpha * emission * (inv @ self.emission_mass), lam

    def point(self, t, rate, base, gain, j, emission=0.0):
        panel = self.panel
        cell = panel.cell(t)
        if cell is None:
            raise ValueError("Position outside material")
        return panel.point(t, rate, base, gain, j) + emission / (
            1 - gain * panel.materials[cell] * panel.fractions[j]
        )


@dataclass(frozen=True)
class State:
    faces: tuple
    response: np.ndarray
    gram: np.ndarray
    field: np.ndarray

    @classmethod
    def empty(cls, old):
        W = old.gain.old.old.g.W
        mass = float(old.gain.old.ceiling * prod(b - a for a, b in W))
        return cls((), np.eye(3), np.diag((mass, mass / 3, mass / 3)), np.zeros(3))

    def changed(self, source, drive, lam, faces=None):
        # The common affine map and the new hidden increment are obtained without old geometry work.
        u = source.vector
        col = self.response @ u
        row = u @ self.gram @ self.response
        denom = 1 - lam * (u @ self.gram @ col)
        step = col * (drive + lam * (u @ self.gram @ self.field)) / denom
        return State(
            self.faces if faces is None else faces,
            self.response + (lam / denom) * np.outer(col, row),
            self.gram,
            self.field + step,
        ), step

    def attach(self, source, drive, lam):
        W = source.panel.face.old.old.g.W
        for old in self.faces:
            separated(old.panel, source.panel, W)
        return self.changed(source, drive, lam, (*self.faces, source))

    def read(self, source, base):
        return base + source.vector @ self.gram @ self.field


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    import mpmath as mp
    import sympy as sp
    from flint import ctx

    from .conic_solid_angle import solid_angle
    from .native_escape_gain import EscapeGain
    from .native_retro_cone import RetroCone
    from .native_wall_outline import compact_edges
    from .rectangle_lamp_program import rectangle
    from .studio_lamp_certificate import scene

    data = scene()
    z = next(s["center"][2] for s in data["sheets"] if s["id"] == "north-wall")
    with mp.workdps(46), ctx.workprec(180):
        edges = compact_edges()
        omega = solid_angle(edges, data["lamp"][:2], data["lamp"][2] - z)
        old = RetroCone.freeze(EscapeGain.freeze(data, edges, omega))
    native = old.gain.old
    g = native.old.g
    origins = (g.W, ((Fr(13, 5), Fr(269, 100)), (Fr(19, 10), Fr(201, 100))))
    supply = np.array([native.old.wall_drive(b, 0) for b in origins])
    panels = []
    geometry_times = []
    for i, (sx, sy) in enumerate(product((-1, 1), repeat=2)):
        center = (Fr(27, 10) + sx * Fr(3, 50), 2 + sy * Fr(2, 25), g.gap / 2)
        plane = Plane.pose(center, (-sx * Fr(3, 5), -sy * Fr(4, 5)), Fr(1, 900))
        a, b, c, d = rectangle(
            ((-Fr(1, 100), Fr(1, 100)), (-Fr(1, 125), Fr(i + 4, 500)))
        )
        mats = (((a, b, c), Fr(4 + i, 9)), ((a, c, d), Fr(9 - i, 10)))
        start = perf_counter_ns()
        panels.append(Prepared.compile(old.mount(plane, mats, origins)))
        geometry_times.append((perf_counter_ns() - start) / 1e6)
    rates = np.array([0.35, 0.85])
    gains = [0.65, 0.57, 0.82, 0.72]
    lamps = [0.0, 0.0, 0.0, 0.5]
    bases = [
        old.gain.bulb(q.panel.face.plane, 0, data["rgb"][0])
        + float(q.panel.face.plane.f(native.core)) * (rates @ supply)
        for q in panels
    ]

    def fresh(ss, local_gains, emits, rates, bases):
        # Dense simultaneous equations in all actual material cells, without pointwise elimination.
        G = State.empty(old).gram
        rows = []
        blocks = []
        diag = []
        rhs = []
        amplitudes = []
        for panel, gain, emit, base in zip(ss, local_gains, emits, bases):
            p = panel.panel
            f = p.face
            for n, mat in enumerate(p.materials):
                rows.append(panel.vector)
                blocks.append(gain * f.alpha * f.cell_area[n])
                amplitudes.append(f.alpha)
                diag.append(1 - gain * mat * p.fractions[0])
                rhs.append(
                    emit * panel.emission_mass[n]
                    + gain * (f.cell_flux[n] @ rates + f.alpha * f.cell_area[n] * base)
                )
        U = np.array(rows)
        A = np.array(amplitudes)
        M = np.diag(diag) - np.array(blocks)[:, None] * (U @ G @ U.T) * A[None, :]
        return U.T @ (A * np.linalg.solve(M, rhs))

    st = State.empty(old)
    previous = []
    for i, p in enumerate(panels):
        start = perf_counter_ns()
        first, lam = p.input(rates, bases[i], gains[i], 0, lamps[i])
        baseline = st
        st, step = st.attach(p, first, lam)
        hand = (perf_counter_ns() - start) / 1000
        # Geometry with newly selected normal and texture, independent row-space computation.
        rank = sp.Matrix([s.exact for s in st.faces]).rank()
        exact = fresh(st.faces, gains, lamps, rates, bases)
        assert rank == min(i + 1, 3)
        assert np.linalg.norm(exact - st.field) < 1e-13 * np.linalg.norm(exact)
        if i == 3:
            A = sp.Matrix([q.exact for q in panels])
            dep = A.T.nullspace()[0]
            assert dep == sp.Matrix([1, -1, -1, 1])
            # Source on the fourth panel alone. Its light reaches the FIRST via the native cavity.
            oracle = fresh(st.faces, gains, [0, 0, 0, 0.1], np.zeros(2), [0] * 4)
            # The known emitter is itself reflected locally at the physical gain.
            current = p.input(np.zeros(2), 0, gains[3], 0, 0.1)[0]
            new_only, delta = st.changed(p, current, 0)
            assert np.linalg.norm(delta - oracle) < 2e-13 * np.linalg.norm(oracle)
            face1 = panels[0]
            pg, _ = face1.panel.face.cells[0]
            t = tuple(sum(z[j] for z in pg) / 3 for j in (0, 1))
            clip = face1.panel.face.project(0, pg, (Fr(261, 100), Fr(199, 100)))
            read = face1.vector @ st.gram @ delta
            assert read > 0 and face1.point(t, np.zeros(2), read, gains[0], 0) > 0
            print(
                "fourth source edit -> first point, first clip, hidden paper",
                face1.point(t, np.zeros(2), read, gains[0], 0),
                face1.panel.clip(clip, 0, np.zeros(2), read, gains[0], 0),
                native.paper(
                    (-0.595, 1.864), lambda w, delta=delta: profile(delta, g.W, w), 0
                ),
            )
            assert np.linalg.norm(
                (new_only.field - st.field) - delta
            ) < 1e-12 * np.linalg.norm(delta)
            assert np.allclose(
                baseline.read(face1, bases[0]) + face1.vector @ st.gram @ step,
                st.read(face1, bases[0]),
                rtol=1e-14,
            )
        print(
            "face count, actual old rank, geometric ms, attach with clear certificates us",
            i + 1,
            rank,
            geometry_times[i],
            hand,
        )
        previous.append((first, lam))

    def edit():
        p = panels[1]
        new = p.input(rates, bases[1], 0.93, 0, lamps[1])
        return st.changed(p, new[0] - previous[1][0], new[1] - previous[1][1])

    update, shift = edit()
    newg = gains.copy()
    newg[1] = 0.93
    ref = fresh(st.faces, newg, lamps, rates, bases)
    assert (
        np.linalg.norm(update.field - ref) < 2e-13 * np.linalg.norm(ref)
        and np.linalg.norm(shift) > 0
    )
    times = []
    for _ in range(501):
        start = perf_counter_ns()
        edit()
        times.append((perf_counter_ns() - start) / 1000)
    tracemalloc.start()
    edit()
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print("material edit including fixed-size inverse update us/B", median(times), peak)


if __name__ == "__main__":
    verify()
