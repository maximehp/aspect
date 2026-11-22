"""Freeze the three-face response before admitting the fourth coating and geometry."""

from collections import Counter
from itertools import combinations

import sympy as sp

from .three_plane_feedback import (
    Network,
    Q,
    check_balances,
    fresh,
    geometry,
    optical_edge,
    scene,
    shutter,
)


def attach():
    old, coats = scene()
    screen = shutter(False)
    counts = Counter()
    laws = geometry(old, coats, [screen], counts)
    net = Network.compile(len(old), laws)
    response = net.response([net.gram(i, f) for i, f in enumerate(old)])
    old_fields = net.fields(
        old, response, [net.moments(i, f, f.emission) for i, f in enumerate(old)]
    )
    # Only after constructing the internal response do we instantiate the attachment.
    faces, new_coats = scene(True)
    new_face = faces[-1]
    new_id = len(old)
    counts.clear()
    # A new opaque object must also be tested against every old chord bundle.
    from .three_plane_feedback import candidate, screen_status

    for i, j in combinations(range(len(old)), 2):
        a, b = old[i].geometry, old[j].geometry
        counts["old chord bounds"] += 1
        if candidate(a, b, new_face.geometry):
            assert screen_status(a, b, new_face.geometry) == "clear"
    edges = {
        (i, new_id): optical_edge(faces, new_coats, i, new_id, [screen], counts)
        for i in range(len(old))
    }
    # Canonical basis on D; keep the incident profile q_i on each existing face.
    from .plane_network import _span

    terms = [(i, a, b) for (i, _), law in edges.items() for a, b in law.factors]
    basis, coords = _span([b for _, _, b in terms])
    assert len(basis) == 1
    q = [sp.S.Zero] * len(old)
    for k, (i, a, _) in enumerate(terms):
        q[i] += a * coords[k, 0]
    b = basis[0]
    # Direct response to the incoming spatial profile from D. Old equilibrated
    # responses to arbitrary supplies use the frozen matrix and exact new moments.
    q_supply = [sp.expand(f.reflectance * qi) for f, qi in zip(old, q, strict=True)]
    moments = [net.moments(i, f, s) for i, (f, s) in enumerate(zip(old, q_supply)) if q[i] != 0]
    packed = []
    it = iter(moments)
    for i in range(len(old)):
        packed.append(next(it) if q[i] != 0 else sp.zeros(len(net.basis[i]), 1))
    scatter = net.scatter(old, response * sp.Matrix.vstack(*packed))
    h = tuple(s + t for s, t in zip(q_supply, scatter, strict=True))
    first = sum(f.integrate(qi * l) for f, qi, l in zip(old, q, old_fields) if qi != 0)
    returned = sum(f.integrate(qi * l) for f, qi, l in zip(old, q, h) if qi != 0)
    attached = []
    for gain in (Q(7, 10), Q(7, 20)):
        gram = new_face.integrate(gain * b * b)
        supply = new_face.integrate(b * new_face.emission)
        amplitude = (supply + gram * first) / (1 - gram * returned)
        fields = tuple(l + hi * amplitude for l, hi in zip(old_fields, h)) + (
            new_face.emission + gain * b * (first + returned * amplitude),
        )
        from dataclasses import replace

        edited = (*old, replace(new_face, reflectance=gain))
        full, reference = fresh(edited, new_coats, [screen])
        assert all(sp.cancel(a - b) == 0 for a, b in zip(fields, reference))
        assert full.columns.cols == 5 and tuple(map(len, full.basis)) == (1, 2, 2, 1)
        check_balances(edited, new_coats, fields)
        assert all(sp.cancel(l - g) != 0 for l, g in zip(fields[:3], old_fields))
        attached.append((gain, amplitude, fields))
    return counts, q, first, returned, attached


if __name__ == "__main__":
    counts, q, first, returned, attachments = attach()
    print("Shared-port experiment:", counts, "new incoming profiles", q)
    print("First and returning gains:", first, returned)
    print("Fourth-face amplitudes:", [(r, c) for r, c, _ in attachments])
