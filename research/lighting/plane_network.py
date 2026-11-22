"""Exact finite feedback shared by several full planar fields."""

from dataclasses import dataclass
from itertools import combinations

import sympy as sp

from .finite_rank_planes import _area
from .surface_geometry import x, y


def _span(functions):
    """A canonical basis and coordinates for rational functions on one open face."""
    if not functions:
        return (), sp.zeros(0, 0)
    den = sp.lcm([sp.denom(sp.cancel(f)) for f in functions])
    polys = [sp.Poly(sp.cancel(f * den), x, y) for f in functions]
    powers = sorted({m for p in polys for m in p.monoms()})
    rows = sp.Matrix([[p.coeff_monomial(m) for m in powers] for p in polys])
    reduced, pivots = rows.rref()
    monomials = sp.Matrix([x**i * y**j for i, j in powers])
    basis = tuple(sp.cancel(f / den) for f in reduced[: len(pivots), :] * monomials)
    return basis, rows[:, list(pivots)]


@dataclass(frozen=True)
class Network:
    basis: tuple
    coupling: sp.Matrix
    columns: sp.Matrix
    rows: sp.Matrix

    @classmethod
    def compile(cls, count, laws):
        functions = [[] for _ in range(count)]
        pairs = []
        for i, j in combinations(range(count), 2):
            law = laws[i, j]
            if law.factors is None:
                raise ValueError("An infinite-rank optical edge needs a different construction")
            for a, b in law.factors:
                pairs.append((i, len(functions[i]), j, len(functions[j])))
                functions[i].append(a)
                functions[j].append(b)
        spans = [_span(fs) for fs in functions]
        basis = tuple(bs for bs, _ in spans)
        offsets = [sum(map(len, basis[:i])) for i in range(count)]
        coupling = sp.zeros(sum(map(len, basis)))
        for i, k, j, l in pairs:
            a, b = spans[i][1].row(k), spans[j][1].row(l)
            si = slice(offsets[i], offsets[i] + len(a))
            sj = slice(offsets[j], offsets[j] + len(b))
            block = a.T * b
            coupling[si, sj] += block
            coupling[sj, si] += block.T
        columns, rows = coupling.rank_decomposition()
        return cls(basis, coupling, columns, rows)

    def gram(self, i, face):
        weights = self.basis[i]
        gram = sp.zeros(len(weights))
        for k, a in enumerate(weights):
            for l in range(k, len(weights)):
                gram[k, l] = gram[l, k] = _area(face, a * face.reflectance * weights[l])
        return gram

    def moments(self, i, face, field):
        return sp.Matrix(len(self.basis[i]), 1, [_area(face, a * field) for a in self.basis[i]])

    def response(self, grams):
        # Evaluate once. This matrix acts on arbitrary exact source moments.
        rank = self.columns.cols
        if not rank:
            return sp.zeros(self.coupling.rows)
        system = sp.eye(rank) - self.rows * sp.diag(*grams) * self.columns
        matrix, rhs = system.to_DM().unify(self.rows.to_DM())
        numerator, denominator = matrix.solve_den(rhs)
        return self.columns * numerator.to_Matrix() / matrix.domain.to_sympy(denominator)

    def scatter(self, faces, amplitudes):
        out = []
        k = 0
        for face, basis in zip(faces, self.basis, strict=True):
            out.append(
                sp.expand(
                    face.reflectance * sum(b * amplitudes[k + j] for j, b in enumerate(basis))
                )
            )
            k += len(basis)
        return tuple(out)

    def fields(self, faces, response, moments):
        scattered = self.scatter(faces, response * sp.Matrix.vstack(*moments))
        return tuple(f.emission + s for f, s in zip(faces, scattered, strict=True))
