"""Measure each exact compilation or edit in isolation; compare with cold construction."""

import json
import sys
import time
import tracemalloc
from collections import Counter
from dataclasses import replace
from functools import partial
from itertools import combinations

import numpy as np
import sympy as sp

from .orthographic_rectangle import OrthoRectangle
from .plane_network import Network
from .region_optics import Camera, project_rectangle
from .three_plane_feedback import (
    Q,
    axes,
    candidate,
    check_balances,
    fresh,
    geometry,
    optical_edge,
    scene,
    shutter,
    x,
    y,
)


def same(fields, reference):
    assert len(fields) == len(reference)
    assert all(sp.cancel(a - b) == 0 for a, b in zip(fields, reference, strict=True))


def project(faces, fields, eye, screen, window):
    # Both camera directions used here are normal to face 0. Its clear axial
    # sheet transmits one. Other faces are edge-on; their projections have zero area.
    visible = []
    for i, (face, field) in enumerate(zip(faces, fields, strict=True)):
        facing = -face.geometry.normal.dot(eye.forward)
        if facing <= 0:
            continue
        assert facing == 1
        blockers = [f.geometry for j, f in enumerate(faces) if j != i] + [screen]
        visible.append(project_rectangle(face.geometry, field, eye, window, blockers))
    assert len(visible) == 1
    view = visible[0]
    assert len(view.image_polygons) == 1 and set(view.image_polygons[0]) == {
        (a, b) for a in window[0] for b in window[1]
    }
    return view


def pixel_field(view, window, width, height):
    """Exact box mean of a bilinear full-window image at all integer pixel indices."""
    p = sp.Poly(view.image_field, x, y)
    if any(i > 1 or j > 1 for i, j in p.monoms()):
        raise ValueError("A higher-degree image needs its own box moment")
    points = [
        (a + (b - a) * (s + Q(1, 2)) / n) for (a, b), s, n in zip(window, (x, y), (width, height))
    ]
    return sp.Poly(p.as_expr().xreplace({x: points[0], y: points[1]}), x, y)


def frame(poly, width, height):
    # Arithmetic evaluates the proven box-mean polynomial; output is linear radiance.
    a, b, c, d = (float(poly.coeff_monomial(k)) for k in (1, x, y, x * y))
    cols, rows = np.arange(width), np.arange(height)[:, None]
    pixels = np.empty((height, width), dtype=np.float64)
    np.multiply(rows, c + d * cols, out=pixels)
    pixels += a + b * cols
    return pixels


def run(trace=False):
    measurements = {}

    def measure(name, fn, counter):
        if trace:
            tracemalloc.start()
        started = time.perf_counter_ns()
        value = fn()
        elapsed = (time.perf_counter_ns() - started) / 1e6
        peak = tracemalloc.get_traced_memory()[1] if trace else None
        if trace:
            tracemalloc.stop()
        measurements[name] = {"ms": round(elapsed, 4), "peak_bytes": peak, "counts": dict(counter)}
        return value

    def field_size(name, fields):
        measurements[name]["field_ops"] = sum(int(sp.count_ops(f)) for f in fields)

    faces, coats = scene()
    opened, closed = shutter(False), shutter(True)
    counts = Counter()
    laws = measure("geometry", lambda: geometry(faces, coats, [opened], counts), counts)
    measurements["geometry"]["kernel_ops"]=sum(int(sp.count_ops(law.density)) for law in laws.values())
    assert [law.rank for law in laws.values()] == [1, 1, 1]
    net = measure("merge", lambda: Network.compile(3, laws), {"pair factorizations merged": 3})
    assert tuple(map(len, net.basis)) == (1, 1, 1) and net.columns.cols == 3
    measurements["merge"]["basis_ops"]=sum(int(sp.count_ops(f)) for basis in net.basis for f in basis)
    measurements["merge"]["global_rank"]=net.columns.cols

    def prepare():
        grams = [net.gram(i, f) for i, f in enumerate(faces)]
        return grams, net.response(grams)

    grams, response = measure("equilibrium", prepare, {"material moments": 3, "small solves": 1})
    measurements["equilibrium"]["response_entries"]=len(response)
    measurements["equilibrium"]["response_bits"]=sum(int(v.p).bit_length()+int(v.q).bit_length() for v in response)

    def supply():
        return [
            net.moments(i, f, f.emission) if f.emission != 0 else sp.zeros(len(net.basis[i]), 1)
            for i, f in enumerate(faces)
        ]

    moments = measure("source", supply, {"source moments": 1})
    fields = measure(
        "publish", lambda: net.fields(faces, response, moments), {"response applications": 1}
    )
    field_size("publish", fields)
    check_balances(faces, coats, fields)

    def checked(blocker, fields, blocked=()):
        exact_net, reference = fresh(faces, coats, [blocker])
        same(fields, reference)
        check_balances(faces, coats, fields, blocked)
        return exact_net, reference

    power = Q(7, 5)

    def intensity():
        return (
            tuple(sp.expand(power * f) for f in fields),
            [power * m for m in moments],
            (replace(faces[0], emission=power * faces[0].emission), *faces[1:]),
        )

    fields, moments, faces = measure("intensity", intensity, {"unit lamp field scalings": 3})
    field_size("intensity", fields)
    checked(opened, fields)

    def redistribute():
        f = replace(faces[0], emission=power * (1 + (x - 1) / 2 + (x - 1) * (y - 1) / 3))
        edited = (f, *faces[1:])
        m = [net.moments(0, f, f.emission), *moments[1:]]
        return net.fields(edited, response, m), m, edited

    fields, moments, faces = measure(
        "source shape", redistribute, {"source moments": 1, "response applications": 1}
    )
    field_size("source shape", fields)
    checked(opened, fields)

    def reflectance():
        f = replace(faces[1], reflectance=(1 + x * y / 10) / 2)
        edited = (faces[0], f, faces[2])
        gram = net.gram(1, f)
        delta = gram[0, 0] - grams[1][0, 0]
        updated = response + delta * response[:, 1] * response[1, :] / (1 - delta * response[1, 1])
        return net.fields(edited, updated, moments), edited, [grams[0], gram, grams[2]], updated

    fields, faces, grams, response = measure(
        "reflectance",
        reflectance,
        {"material moments": 1, "rank-one response updates": 1, "response applications": 1},
    )
    field_size("reflectance", fields)
    checked(opened, fields)

    counts = Counter()

    def move():
        edited = laws.copy()
        for i, j in combinations(range(3), 2):
            a, b = faces[i].geometry, faces[j].geometry
            counts["old/new candidate tests"] += 1
            if candidate(a, b, opened) or candidate(a, b, closed):
                edited[i, j] = optical_edge(faces, coats, i, j, [closed], counts)
        return edited

    updated_laws = measure("shutter geometry", move, counts)
    assert [law.rank for law in updated_laws.values()] == [0, 1, 1]
    new = measure(
        "shutter merge", lambda: Network.compile(3, updated_laws), {"coupling assemblies": 1}
    )
    assert new.basis == net.basis and new.columns.cols == 2
    measurements["shutter merge"]["global_rank"]=new.columns.cols
    new_response = measure("shutter equilibrium", lambda: new.response(grams), {"small solves": 1})
    fields = measure(
        "shutter publish",
        lambda: new.fields(faces, new_response, moments),
        {"response applications": 1},
    )
    field_size("shutter publish", fields)
    _, reference = checked(closed, fields, [(0, 1)])
    window = ((sp.S.Zero, Q(3, 16)),) * 2
    eye = Camera((3, 1, Q(5, 4)), axes[1], (0, 0, -1))
    moved = replace(eye, origin=(3, Q(33, 32), Q(39, 32)))
    direct = measure(
        "orthographic prepare",
        lambda: OrthoRectangle.prepare(faces, fields, eye, [closed]),
        {"field coefficient extractions": 1, "blocker boxes": 3},
    )
    for name, pose in [("camera", eye), ("camera move", moved)]:
        view = measure(
            name,
            partial(project, faces, fields, pose, closed, window),
            {"whole-region projections": 1, "transfer integrations": 0, "equilibrium solves": 0},
        )
        ref = project(faces, reference, pose, closed, window)
        same((view.integral, view.image_field), (ref.integral, ref.image_field))
        coefficients, whole = measure(
            name + " direct read",
            partial(direct.read, pose.origin, window),
            {"whole-region primitives": 1, "transfer integrations": 0, "equilibrium solves": 0},
        )
        image = sum(sp.Rational(c) * m for c, m in zip(coefficients, (1, x, y, x * y)))
        same((whole, image), (ref.integral, ref.image_field))
        field_size(name, [view.integral, view.image_field])
        for width, height in [(160, 90)] if name == "camera" else [(160, 90), (3840, 2160)]:
            key = f"{name} {width}x{height}"
            p = measure(
                key + " box",
                partial(pixel_field, view, window, width, height),
                {"pixel polynomials": 1},
            )
            exact = pixel_field(ref, window, width, height)
            assert exact == p
            # Sum every pixel exactly by polynomial sums, independent of frame writing.
            mean = p.as_expr().xreplace({x: Q(width - 1, 2), y: Q(height - 1, 2)})
            assert sp.cancel(mean * window[0][1] * window[1][1] - view.integral) == 0
            pixels = measure(
                key + " write",
                partial(frame, p, width, height),
                {
                    "pixel writes": width * height,
                    "transfer integrations": 0,
                    "equilibrium solves": 0,
                },
            )
            assert np.array_equal(pixels, frame(exact, width, height))
            measurements[key + " write"]["output_bytes"] = pixels.nbytes
            field_size(key + " box", [p.as_expr()])
    return measurements


if __name__ == "__main__":
    print(json.dumps(run("--memory" in sys.argv), indent=2))
