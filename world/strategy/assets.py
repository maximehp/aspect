"""Asset payload screen. No renders. Python 3.10+, NumPy, Pillow, Node, internet."""

import base64
import hashlib
import io
import json
import platform
import shutil
import signal
import statistics
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path
from urllib.request import urlopen

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "compiler/gallery"))
import radial
import turned


def encode(x):
    return json.dumps(x, separators=(",", ":"), default=lambda y: y.tolist()).encode()


def tooling(d):
    # Execute only the two pinned upstream module files. Nothing installed or vendored.
    url = "https://registry.npmjs.org/meshoptimizer/-/meshoptimizer-1.3.0.tgz"
    data = urlopen(url, timeout=30).read()
    if (
        base64.b64encode(hashlib.sha512(data).digest())
        != b"2oZqMAcEEiCtXWUjIGtZ71oPx1B0ZxYGTqIKsXB1wzWFhleNsCFxQuUJzgCV706bRcwPWtMGf1odmQvAcqKkIw=="
    ):
        raise ValueError("unexpected meshoptimizer archive")
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as t:
        for k in ["encoder", "decoder"]:
            (d / (k + ".mjs")).write_bytes(
                t.extractfile(
                    "package/meshopt_encoder.js"
                    if k == "encoder"
                    else "package/meshopt_decoder.mjs"
                ).read()
            )
    shutil.copy(here / "assets.mjs", d)


def source(error):
    recipes = []
    poses = []
    trees = []
    for tree, p, u, v, mat, obj, spheroid in turned.assemblies(error):
        key = encode(["spheroid", spheroid] if spheroid else tree)
        if key not in recipes:
            recipes.append(key)
            trees.append(tree)
        poses.append([recipes.index(key), p, u, v, mat, obj])
    return b"[" + b",".join(recipes) + b"]", encode(poses), trees


def generate(recipe, error):
    def tree(t):
        if t[0] == "profile":
            return radial.profile(t[1])
        if t[0] == "spheroid":
            _, r, h, half = t[1]
            a = np.pi * (0.5 if half else 1.0)
            n = max(4, int(np.ceil(a / (2 * np.arccos(1 - error / max(r, h))))))
            if not half:
                n += n % 2
            x = np.linspace(np.pi / 2 - a, np.pi / 2, n + 1)
            y = r * np.cos(x)
            y[-1] = 0
            if not half:
                y[0] = 0
            return radial.profile(np.stack([h * np.sin(x), y], axis=1))
        return t[0], tree(t[1]), tree(t[2])

    return [mesh(tree(x), error) for x in json.loads(recipe)]


def mesh(t, error):
    return radial.revolve(t, [0, 0, 0], [1, 0, 0], [0, 1, 0], error)


def main(d):
    tooling(d)
    print(platform.python_version(), np.__version__, flush=True)
    parts = {}

    def store(name, meshes):
        for variant in ("f", "q"):
            key = name + variant
            parts[key] = len(meshes)
            for j, (v, t) in enumerate(meshes):
                # Weld equal attribute tuples. Keep hard normals and UV seams.
                used, t = np.unique(t, return_inverse=True)
                v = v[used]
                a, b = np.unique(v, axis=0, return_inverse=True)
                a.astype("<f4").tofile(d / f"{key}{j}v")
                b.reshape(-1)[t].astype("<u4").tofile(d / f"{key}{j}i")

    for i, error in enumerate([0.00035, 0.00005]):
        recipe, poses, trees = source(error)
        if not i:
            (d / "recipe").write_bytes(recipe)
            (d / "placements").write_bytes(poses)
        assert (
            recipe == (d / "recipe").read_bytes()
            and poses == (d / "placements").read_bytes()
        )
        times = []
        for k in range(9):
            t = time.perf_counter()
            meshes = generate(recipe, error)
            times.append((time.perf_counter() - t) * 1000)
        for (v, ix), tree in zip(meshes, trees):
            a, b = mesh(tree, error)
            if v.tobytes() != a.tobytes() or ix.tobytes() != b.tobytes():
                raise ValueError("source replay")
        print(
            "error",
            error,
            "prototypes",
            len(trees),
            "placements",
            len(json.loads(poses)),
            "generated_bytes",
            sum(v.nbytes + ix.nbytes for v, ix in meshes),
            "generate_ms",
            statistics.median(times[2:]),
            "expanded triangles",
            sum(len(meshes[p[0]][1]) for p in json.loads(poses)),
            flush=True,
        )
        store(str(i), meshes)
    rest = turned.f.m.observatory()
    for b in rest["ellipses"]:
        b["interiorSides"] = 32
    (d / "rest").write_bytes(encode(rest))
    turned.f.m.finishes(d)
    print(
        "shared gallery texture bytes", sum(p.stat().st_size for p in d.glob("*.png"))
    )
    town = here.parents[1] / "benchmarks/aspect-world/assets/town_view"
    s = json.loads((town / "scene.json").read_bytes())
    v = np.fromfile(town / s["vertices"], "<f4").reshape(-1, 8)
    ix = np.fromfile(town / s["indices"], "<u4")
    # One indexed prototype per source mesh primitive in this packet.
    assert len(set((a["mesh"], a["primitive"]) for a in s["draws"])) == len(s["draws"])
    (d / "townmeta").write_bytes(
        encode([s["materials"], [[a["material"], a["object"]] for a in s["draws"]]])
    )
    store("town", [(v, ix[a["first"] : a["first"] + a["count"]]) for a in s["draws"]])
    print(
        "shared town texture bytes",
        sum(p.stat().st_size for p in town.glob("*.png")),
        flush=True,
    )
    (d / "parts").write_bytes(encode(parts))
    subprocess.run(["node", "assets.mjs"], cwd=d, check=True)


if __name__ == "__main__":

    def stop(signum, frame):
        raise SystemExit(128 + signum)

    signal.signal(signal.SIGTERM, stop)
    with tempfile.TemporaryDirectory() as q:
        main(Path(q))
