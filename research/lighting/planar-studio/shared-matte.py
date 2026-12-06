"""Settle a nonnegative, conforming reflected field on the registered optical operator."""

from scipy.linalg import qr
from scipy.sparse.csgraph import connected_components
import json
from pathlib import Path
import sys
import resource
from time import perf_counter
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu, gmres, LinearOperator


def trace_constraints(charts, contacts, count):
    # Only edges on the same side of the same material can share a trace.
    groups = {}
    for c in charts:
        if c['dead'] or 'axes' in c or 'uvQuad' in c:
            continue
        p, off, b = c['degree'], c['off'], c['bounds']
        if p != 2:
            raise ValueError('Expected biquadratic planar elements')
        grid = np.arange(off, off + 9).reshape(3, 3)
        for axis in range(2):
            lo, hi = b[2 - 2 * axis : 4 - 2 * axis]
            for side in range(2):
                level = b[2 * axis + side]
                key = c['owner'], c['sign'], axis, round(level, 12)
                ids = (grid if not axis else grid.T)[2 * side]
                inner = (grid if not axis else grid.T)[1]
                width = b[2 * axis + 1] - b[2 * axis]
                groups.setdefault(key, []).append((side, lo, hi, ids, inner, width))
    rr, cc, vv = [], [], []
    dr, dc, dv = [], [], []
    interfaces = excluded = 0
    thin_joins = []
    tol = 2e-12
    for (owner, sign, axis, level), edges in groups.items():
        for side, a, b, ids, inner, width in edges:
            if side:
                continue
            for opposite, lo, hi, other, adjacent, breadth in edges:
                start, end = max(a, lo), min(b, hi)
                if side == opposite or end - start <= tol:
                    continue
                if any(
                    abs(v[axis] - level) + abs(w[axis] - level) < tol
                    and min(max(v[1 - axis], w[1 - axis]), end)
                    - max(min(v[1 - axis], w[1 - axis]), start)
                    > tol
                    for v, w in contacts[owner]
                ):
                    excluded += 1
                    continue
                # Equality of the three Bernstein ordinates on the shared subinterval.
                span = min(width, breadth)
                weight = np.sqrt((end - start) * max(width, breadth)) * span
                # Two projected grading events can agree to the precision of
                # the visibility construction. Across an artificial sliver,
                # continue the neighbouring polynomial slope as well as its
                # value. The physical contact exclusions above still apply.
                if span < 1e-6 * max(width, breadth):
                    thin_joins.extend(range(3 * interfaces, 3 * interfaces + 3))
                for sign, coords, middle, size, bounds in [
                    (1, ids, inner, width, (a, b)),
                    (-1, other, adjacent, breadth, (lo, hi)),
                ]:
                    x, y = bounds
                    u, v = np.clip([(start - x) / (y - x), (end - x) / (y - x)], 0, 1)
                    for j, (l, r) in enumerate([(u, u), (u, v), (v, v)]):
                        for i, w in zip(coords, [(1 - l) * (1 - r), l * (1 - r) + r * (1 - l), l * r]):
                            if abs(w) > 1e-14:
                                rr.append(3 * interfaces + j)
                                cc.append(i)
                                vv.append(sign * w)
                        for boundary, inside, w in zip(
                            coords, middle, [(1 - l) * (1 - r), l * (1 - r) + r * (1 - l), l * r]
                        ):
                            if abs(w) > 1e-14:
                                dr.extend([3 * interfaces + j] * 2)
                                dc.extend([boundary, inside])
                                dv.extend([weight * w / size, -weight * w / size])
                interfaces += 1
    C = sparse.csr_matrix((vv, (rr, cc)), shape=(3 * interfaces, count))
    D = sparse.csr_matrix((dv, (dr, dc)), shape=C.shape)
    if thin_joins:
        slope = D[thin_joins]
        norm = np.asarray(abs(slope).sum(axis=1)).ravel()
        C = sparse.vstack((C, sparse.diags(1 / norm) @ slope), format='csr')
    return C, D, dict(interfaces=interfaces, physicalExclusions=excluded, thinJoins=len(thin_joins) // 3)


def independent(C):
    # Only trace rows sharing an ordinate can be dependent. Factor each small
    # component separately, including after the positivity constraints change.
    C = C[np.diff(C.indptr) > 0]
    A = abs(C)
    count, labels = connected_components(A @ A.T, directed=False)
    selected = []
    for i in range(count):
        idx = np.flatnonzero(labels == i)
        sub = C[idx]
        dense = sub[:, np.unique(sub.indices)].toarray()
        _, r, piv = qr(dense.T, mode='economic', pivoting=True)
        selected.extend(idx[piv[: np.count_nonzero(abs(np.diag(r)) > 1e-10)]])
    return C[np.sort(np.asarray(selected, dtype=int))]


def solve(folder, packet, contacts, coating=None):
    clock = perf_counter()
    charts = packet['charts']
    rhs = np.fromfile(folder / 'rhs').reshape(-1, 3)
    n = len(rhs)
    constraints, derivatives, stats = trace_constraints(charts, contacts, n)
    K = sparse.csr_matrix(
        (
            np.fromfile(folder / 'values'),
            np.fromfile(folder / 'columns', np.int32),
            np.fromfile(folder / 'ptr', np.int32),
        ),
        shape=(n, n),
    )
    rho = np.fromfile(folder / 'rho').reshape(-1, 3)
    if coating is not None:
        owner = json.loads((folder / 'material-owner.json').read_text())
        active = np.zeros(n, bool)
        for c in charts:
            if c['owner'] == owner and not c['dead']:
                active[c['off'] : c['off'] + (c['degree'] + 1) ** 2] = True
        original = rho[active][0].copy()
        if not np.all(rho[active] == original) or (original <= 0).any():
            raise ValueError('Missing reference donor channels')
        color = np.asarray(coating, dtype=float)
        if color.shape != (3,) or not np.all((color >= 0) & (color <= 1)):
            raise ValueError('Invalid Lambertian channels')
        rhs = rhs + np.fromfile(folder / 'source-donor').reshape(n, 3) * (color / original - 1)
        rho[active] = color
    starts, rows = json.loads((folder / 'basis.json').read_text())
    lengths = np.array(list(map(len, rows)))
    B = sparse.csr_matrix(
        (
            np.concatenate(rows),
            np.concatenate([s + np.arange(l) for s, l in zip(starts, lengths)]),
            np.r_[0, np.cumsum(lengths)],
        ),
        shape=(n, n),
    )
    transforms = {1: np.array([[1, -1], [1, 1]]), 2: np.array([[1, -1, 1], [1, 0, -3], [1, 1, 1]])}
    inverse = {p: np.linalg.inv(np.kron(a, a)) for p, a in transforms.items()}
    lift = sparse.block_diag(
        [sparse.csr_matrix(inverse[c['degree']]) for c in charts if not c['dead']], format='csr'
    )
    evaluation = B @ lift
    mass = np.ones(n)
    for c in charts:
        if 'axes' not in c and not c['dead']:
            l, r, b, t = c['bounds']
            mass[c['off'] : c['off'] + (c['degree'] + 1) ** 2] = (r - l) * (t - b)
    test = evaluation.T @ sparse.diags(mass)
    penalty = 0.025 * (derivatives.T @ derivatives)
    mass_matrix = (test @ evaluation + penalty).tocsc()
    values, bands = [], []
    for k in range(3):

        def balance(x):
            return mass_matrix @ x - test @ (rho[:, k] * (K @ (lift @ x)))

        drive = test @ (rho[:, k] * rhs[:, k])
        live = rho[:, k] > 0
        z = np.zeros(len(live))
        if not np.any(live):
            values.append(z)
            bands.append(dict(active=n, rounds=0, equilibrium=0.0, trace=0.0))
            continue
        for it in range(len(z) + 1):
            C = independent(constraints[:, live].tocsr())
            size = int(live.sum())
            norm = sparse.bmat([[mass_matrix[live, :][:, live], C.T], [C, None]], format='csc')
            factor = splu(norm)

            def action(x):
                full = np.zeros(n)
                full[live] = x[:size]
                return np.r_[balance(full)[live] + C.T @ x[size:], C @ x[:size]]

            system = LinearOperator(norm.shape, matvec=action, dtype=np.float64)
            pre = LinearOperator(system.shape, matvec=factor.solve)
            result, status = gmres(
                system,
                np.r_[drive[live], np.zeros(C.shape[0])],
                M=pre,
                rtol=2e-13,
                atol=1e-14,
                restart=40,
                maxiter=12,
            )
            if status:
                raise ArithmeticError(f'Unsettled constrained room {status}')
            z[live] = result[: sum(live)]
            bad = z < -1e-12
            if not np.any(bad):
                break
            z[bad] = 0
            live[bad] = False
        z = np.maximum(0, z)
        values.append(z)
        bands.append(
            dict(
                active=int(sum(~live)),
                rounds=it + 1,
                equilibrium=float(np.max(abs((balance(z) - drive)[live] + C.T @ result[sum(live) :]))),
                trace=float(np.max(abs(constraints @ z), initial=0.0)),
            )
        )
    stats.update(
        seconds=perf_counter() - clock,
        bands=bands,
        full=n,
        transferEntries=K.nnz,
        peakRSSBytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        * (1 if sys.platform == 'darwin' else 1024),
    )
    return np.column_stack(values), stats


if __name__ == '__main__':
    folder, geometry, output = map(Path, sys.argv[1:4])
    data = json.loads(geometry.read_text())
    coeff, stats = solve(
        folder, data, data['contacts'], json.loads(sys.argv[4]) if len(sys.argv) > 4 else None
    )
    coeff.tofile(output)
    print(json.dumps(stats), flush=True)
