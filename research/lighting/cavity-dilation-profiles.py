"""Small independent tests for the dilation construction in TRANSPORT.md.

The profile calculation uses unit-square moments. Gauss nodes are used only in
the separate reference, which solves the original physical surface equations.
"""
from collections import Counter
from itertools import combinations_with_replacement, product
from math import comb, factorial, prod
from time import perf_counter

import numpy as np
from numpy.polynomial.legendre import leggauss


P = np.array([[-.61, 1.11], [.96, 2.92]])
W = np.array([[-3.4, 3.4], [0., 3.7]])
H = .04
RHO = (.92, .82)
SCALE = 1.e-7
DEGREE = 5
POINT = np.array([-.609, 2.09])
WALL_POINT = np.array([-.73, 2.15])
CLIP = ((0., .25), (.5, .75))


def widths(face):
    return face[:, 1] - face[:, 0]


def mean_power(exponent):
    return 1 / prod(i + 1 for i in exponent)


def clip_power(exponent):
    return prod((b ** (i + 1) - a ** (i + 1)) / (i + 1)
                for (a, b), i in zip(CLIP, exponent))


def distance_terms():
    offset = P[:, 0] - W[:, 0]
    result = [((0, 0, 0, 0), np.dot(offset, offset) / H**2)]
    for i in range(2):
        p, w, d = widths(P)[i], widths(W)[i], offset[i]
        for a, b, value in [(1, 0, 2*d*p), (0, 1, -2*d*w), (2, 0, p*p),
                            (0, 2, w*w), (1, 1, -2*p*w)]:
            exponent = [0]*4
            exponent[i], exponent[2+i] = a, b
            result.append((tuple(exponent), value / H**2))
    return result


def atoms_up_to(degree):
    terms = distance_terms()
    atoms = []
    for k in range(degree + 1):
        for ids in combinations_with_replacement(range(len(terms)), k):
            exp = tuple(sum(terms[j][0][i] for j in ids) for i in range(4))
            weight = (-1)**k * (k+1) * factorial(k)
            weight //= prod(factorial(n) for n in Counter(ids).values())
            atoms.append((k, exp, weight * prod(terms[j][1] for j in ids)))
    return atoms


def multisets(atoms, count, budget, start=0):
    if count == 0:
        yield ()
        return
    for i in range(start, len(atoms)):
        degree = atoms[i][0]
        if degree * count > budget:
            break
        for rest in multisets(atoms, count-1, budget-degree, i):
            yield (i, *rest)


def coefficient_for_counts(counts, source, end, transitions):
    """Polarize a homogeneous scalar polynomial using unit-square constants."""
    length = sum(counts)
    if length == 1:
        return np.outer(source[0], end[0])
    result = np.zeros((source.shape[1], end.shape[1]))
    for j in product(*(range(count+1) for count in counts)):
        if not any(j):
            continue
        sign = (-1)**(length-sum(j))
        factor = sign * prod(comb(c, v) for c, v in zip(counts, j))
        middle = np.linalg.matrix_power(transitions * j, length - 1)
        result += factor * ((source.T * j) @ middle @ end)
    return result / prod(factorial(c) for c in counts)


def profile_response():
    atoms = atoms_up_to(DEGREE-1)
    c_p = RHO[0] * prod(widths(W)) / (np.pi * H**2)
    c_w = RHO[1] * prod(widths(P)) / (np.pi * H**2)
    x = (POINT - P[:, 0]) / widths(P)
    wall_x = (WALL_POINT - W[:, 0]) / widths(W)
    total = np.array([[0., 0., 1.], [0., 0., WALL_POINT[0]]])
    returned = np.zeros_like(total)
    for length in range(1, DEGREE+1):
        remaining = DEGREE - length
        for fwd in multisets(atoms, (length+1)//2, remaining):
            used = sum(atoms[i][0] for i in fwd)
            for back in multisets(atoms, length//2, remaining-used):
                inventory = Counter([(0, i) for i in fwd] + [(1, i) for i in back])
                labels = list(inventory)
                source, end, incoming, outgoing = [], [], [], []
                weight = 1.
                for (leg, i), count in inventory.items():
                    k, exp, value = atoms[i]
                    a, b = exp[:2], exp[2:]
                    inp, out = (b, a) if leg == 0 else (a, b)
                    incoming.append(inp)
                    outgoing.append(out)
                    m = mean_power(inp)
                    affine = W[0, 0]*m + widths(W)[0]*mean_power((inp[0]+1, inp[1]))
                    source.append([m, affine] if leg == 0 else [0., 0.])
                    end.append([prod(x**out), clip_power(out), 0.] if leg == 0
                               else [0., 0., prod(wall_x**out)])
                    c = c_p if leg == 0 else c_w
                    weight *= (value * c * SCALE**(k+1))**count
                transitions = np.array([
                    [mean_power(tuple(u+v for u, v in zip(a, b))) if li[0] != lj[0] else 0.
                     for lj, b in zip(labels, incoming)] for li, a in zip(labels, outgoing)
                ])
                value = weight * coefficient_for_counts(tuple(inventory.values()),
                                                        np.asarray(source), np.asarray(end),
                                                        transitions)
                total += value
                if length > 1:
                    returned += value
    return total, returned


def original_equations():
    node, weight = leggauss(10)
    nodes = np.array(list(product((node+1)/2, repeat=2)))
    weights = np.outer(weight, weight).ravel()/4
    paper, wall = [face[:, 0] + nodes * widths(face) for face in (P, W)]

    def kernel(receivers, sources):
        dist2 = ((receivers[:, None, :] - sources[None, :, :])**2).sum(axis=2)
        return (SCALE / (np.pi * H**2)) / (1+SCALE*dist2/H**2)**2

    physical = kernel(paper, wall)
    forward = RHO[0]*prod(widths(W)) * physical * weights
    back = RHO[1]*prod(widths(P)) * physical.T * weights
    drive = np.stack((np.ones(len(wall)), wall[:, 0]), axis=1)
    # Form the return separately to avoid subtracting nearly equal wall fields.
    delta_wall = np.linalg.solve(np.eye(len(wall))-back@forward, back@forward@drive)
    lo, hi = np.array(CLIP).T
    region = P[:, 0] + widths(P)*(lo+nodes*(hi-lo))
    detector = np.vstack((kernel(POINT[None, :], wall),
                          prod(hi-lo)*weights@kernel(region, wall)))
    detector *= RHO[0]*prod(widths(W))*weights
    paper_settled = forward @ (drive + delta_wall)
    wall_return = RHO[1]*prod(widths(P))*(kernel(WALL_POINT[None, :], paper)*weights) @ paper_settled
    baseline = np.array([1., WALL_POINT[0]])
    return (np.vstack((detector@(drive+delta_wall), baseline+wall_return)).T,
            np.vstack((detector@delta_wall, wall_return)).T)


if __name__ == "__main__":
    start = perf_counter()
    profiles = profile_response()
    print("profile evaluation seconds", perf_counter()-start)
    references = original_equations()
    np.set_printoptions(precision=13)
    for name, profile, reference in zip(("paper, clip, wall", "return alone"), profiles, references):
        error = np.max(np.abs(profile-reference))
        print(name, "\nprofile\n", profile, "\noriginal\n", reference, "\nmax difference", error)
        if error > 1.e-13:
            raise AssertionError("profile and physical reference differ")
