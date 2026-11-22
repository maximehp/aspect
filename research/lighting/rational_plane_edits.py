"""Exact coefficient updates on certified rational polynomial ports, after geometry preparation."""

import tracemalloc
from collections import Counter
from dataclasses import dataclass, replace
from fractions import Fraction as F
from statistics import median
from time import perf_counter_ns

import sympy as sp

from .plane_network import Network
from .three_plane_feedback import Q, fresh, geometry, scene, shutter, x, y


def coefficients(expr):
    return {m: F(v) for m, v in sp.Poly(expr, x, y).terms() if v}


def add(a, b, scale=1):
    out = a.copy()
    for m, c in b.items():
        value = out.get(m, 0) + scale * c
        if value:
            out[m] = value
        elif m in out:
            del out[m]
    return out


def multiply(a, b):
    out = {}
    for (i, j), u in a.items():
        for (k, l), v in b.items():
            m = i + k, j + l
            out[m] = out.get(m, 0) + u * v
    return {m: v for m, v in out.items() if v}


def expression(p):
    return sum(sp.Rational(c) * x**i * y**j for (i, j), c in p.items())


class AreaMoment:
    def __init__(self, weight, geom):
        self.weight = weight
        self.axes = tuple(tuple(map(F, b)) for b in (geom.x_bounds, geom.y_bounds))
        self.values = {}
        self.misses = 0

    def __call__(self, polynomial):
        total = 0
        for (i, j), c in polynomial.items():
            if (i, j) not in self.values:
                (a, b), (u, v) = self.axes
                self.values[i, j] = sum(
                    w
                    * (b ** (i + k + 1) - a ** (i + k + 1))
                    * (v ** (j + l + 1) - u ** (j + l + 1))
                    / ((i + k + 1) * (j + l + 1))
                    for (k, l), w in self.weight.items()
                )
                self.misses += 1
            total += c * self.values[i, j]
        return total


@dataclass(frozen=True)
class RationalFields:
    direct: tuple
    weights: tuple
    amplitude: tuple
    matrix: tuple

    def field(self, i):
        return add(self.direct[i], self.weights[i], self.amplitude[i])


class OnePortEdits:
    def __init__(self, net, faces):
        if any(len(bs) != 1 for bs in net.basis):
            raise ValueError("Each face must have one certified independent local port")
        self.basis = [coefficients(bs[0]) for bs in net.basis]
        self.source = [AreaMoment(w, f.geometry) for w, f in zip(self.basis, faces)]
        self.material = [AreaMoment(multiply(w, w), f.geometry) for w, f in zip(self.basis, faces)]
        self.rho = tuple(coefficients(f.reflectance) for f in faces)
        grams = [sp.Matrix([[self.material[i](r)]]) for i, r in enumerate(self.rho)]
        response = net.response(grams)
        matrix = tuple(tuple(map(F, row)) for row in response.tolist())
        direct = tuple(coefficients(f.emission) for f in faces)
        e = [fn(d) for fn, d in zip(self.source, direct)]
        amplitudes = tuple(sum(m * z for m, z in zip(row, e)) for row in matrix)
        self.state = RationalFields(
            direct, tuple(multiply(w, r) for w, r in zip(self.basis, self.rho)), amplitudes, matrix
        )

    def light(self, old, i, after):
        delta = add(after, old.direct[i], -1)
        change = self.source[i](delta)
        direct = old.direct[:i] + (after,) + old.direct[i + 1 :]
        amplitudes = tuple(a + row[i] * change for a, row in zip(old.amplitude, old.matrix))
        return replace(old, direct=direct, amplitude=amplitudes)

    def material_delta(self, old, i, delta):
        # Update both the solution for this light and the reusable response to
        # every subsequent light. No geometric quantities are reconstructed.
        dg = self.material[i](delta)
        M = old.matrix
        ratio = dg / (1 - M[i][i] * dg)
        amplitudes = tuple(
            a + ratio * row[i] * old.amplitude[i] for a, row in zip(old.amplitude, M)
        )
        matrix = tuple(tuple(v + ratio * row[i] * M[i][j] for j, v in enumerate(row)) for row in M)
        weights = list(old.weights)
        weights[i] = add(weights[i], multiply(self.basis[i], delta))
        return replace(old, weights=tuple(weights), amplitude=amplitudes, matrix=matrix)


def check():
    faces, coats = scene()
    screen = shutter(False)
    net = Network.compile(len(faces), geometry(faces, coats, [screen], Counter()))
    start = perf_counter_ns()
    editor = OnePortEdits(net, faces)
    prep = (perf_counter_ns() - start) / 1e6
    # This new source has a mixed degree-nine feature and is nonnegative on the
    # complete rectangle. No basis or degree limit was chosen during preparation.
    source = coefficients(1 + (x - 1) ** 5 * (y - 1) ** 4 + Q(3, 8) * (y - 1))
    edit = coefficients((x - 1) ** 2 * (y - 1) ** 2 / 10)
    s0 = editor.state

    def measure(name, fn):
        t = perf_counter_ns()
        v = fn()
        cold = (perf_counter_ns() - t) / 1e6
        timings = []
        for _ in range(101):
            t = perf_counter_ns()
            fn()
            timings.append((perf_counter_ns() - t) / 1e6)
        tracemalloc.start()
        fn()
        peak = tracemalloc.get_traced_memory()[1]
        tracemalloc.stop()
        print(
            name,
            "cold/warm median ms",
            cold,
            median(timings),
            "warm traced bytes",
            peak,
            flush=True,
        )
        return v

    def data(state):
        return [expression(state.field(i)) for i in range(len(faces))]

    def verify(state, authored):
        _, ref = fresh(authored, coats, [screen])
        assert all(sp.cancel(f - g) == 0 for f, g in zip(data(state), ref))

    before = editor.source[0].misses
    s1 = measure("new light shape", lambda: editor.light(s0, 0, source))
    print("new exact monomial moments", editor.source[0].misses - before)
    edited = (replace(faces[0], emission=expression(source)), *faces[1:])
    verify(s1, edited)
    before = editor.material[1].misses
    s2 = measure("changed material", lambda: editor.material_delta(s1, 1, edit))
    print("new material moments", editor.material[1].misses - before)
    edited = (
        edited[0],
        replace(edited[1], reflectance=edited[1].reflectance + expression(edit)),
        edited[2],
    )
    verify(s2, edited)
    s3 = measure("later independent lamp", lambda: editor.light(s2, 2, {(1, 1): F(1, 5)}))
    verify(s3, (*edited[:2], replace(edited[2], emission=x * y / 5)))
    measure("publish three expanded polynomials", lambda: tuple(s3.field(i) for i in range(3)))
    print("prepare ms", prep, "final monomials", tuple(len(s3.field(i)) for i in range(3)))


if __name__ == "__main__":
    check()
