"""Verify placed triangles against the portable flat control in bounded chunks."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').digest()


def check(flat, compact):
    def inputs(root):
        s = json.loads((root / 'scene.json').read_text())
        v = np.memmap(root / s['vertices'], '<f4', 'r').reshape(-1, 8)
        i = np.memmap(root / s['indices'], '<u4', 'r')
        return s, v, i

    a, va, ia = inputs(flat)
    b, vb, ib = inputs(compact)
    if a.get('instances') or not b.get('instances'):
        raise ValueError('supply a flat packet followed by its placed counterpart')
    if a['materials'] != b['materials'] or json.loads((flat / 'frames.json').read_text()) != json.loads((compact / 'frames.json').read_text()):
        raise ValueError('material or motion mismatch')
    for m in a['materials']:
        for key in ('texture', 'mrTexture', 'emissiveTexture', 'normal'):
            if m.get(key) and digest(flat / m[key]) != digest(compact / m[key]):
                raise ValueError('texture mismatch')
    peak = np.zeros(2)
    spans = set()
    for j, (x, y) in enumerate(zip(a['draws'], b['draws'], strict=True)):
        if any(x[k] != y[k] for k in ('object', 'material', 'count')):
            raise ValueError(f'placement {j} binding mismatch')
        spans.add((y['first'], y['count']))
        M = np.asarray(y.get('affine', np.eye(4)[:3]), dtype=np.float32)
        A = M[:, :3]
        normal = np.linalg.inv(A)
        for lo in range(0, x['count'], 65536):
            n = min(65536, x['count'] - lo)
            p, q = (v[i[d['first'] + lo:d['first'] + lo + n]]
                    for v, i, d in ((va, ia, x), (vb, ib, y)))
            pos = q[:, :3] @ A.T + M[:, 3]
            N = q[:, 3:6] @ normal
            N /= np.linalg.norm(N, axis=1)[:, None]
            ref = p[:, 3:6] / np.linalg.norm(p[:, 3:6], axis=1)[:, None]
            dp = np.abs(pos - p[:, :3])
            dn = np.abs(N - ref)
            tol = 2.e-6 * (1 + np.abs(q[:, :3]) @ np.abs(A.T) + np.abs(M[:, 3]))
            if not (np.all(dp <= tol) and np.all(dn <= 2.e-5) and np.array_equal(p[:, 6:], q[:, 6:])):
                raise ValueError(f'placement {j} position, normal, winding or UV mismatch')
            peak = np.maximum(peak, [dp.max(), dn.max()])
    print(f"{len(b['draws'])} placements, {len(spans)} spans, {len(ia)//3} placed and "
          f"{len(ib)//3} stored triangles. Geometry bytes {va.nbytes+ia.nbytes} -> {vb.nbytes+ib.nbytes}. "
          f"Peak CPU float position and unit normal component differences {peak.tolist()}. "
          "This input check does not verify rendered visibility or speed.")


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('flat', type=Path)
    p.add_argument('compact', type=Path)
    args = p.parse_args()
    check(args.flat, args.compact)
