"""Screen opaque packet draws for shared shapes under signed axis permutations.

Keep this diagnostic outside runtime. Compare corresponding triangle corners,
anchoring translations at the first vertex. The common unit is 2**-149 so
all binary32 coordinate differences and squared distances are exact integers.
"""
import argparse
from array import array
from collections import defaultdict
from functools import lru_cache
from itertools import permutations, product
import json
import math
from pathlib import Path
import sys


@lru_cache(maxsize=65536)
def coordinate(bits):
    e, m = (bits >> 23) & 255, bits & 0x7fffff
    if e == 255:
        raise ValueError('nonfinite position')
    return (-1 if bits >> 31 else 1) * ((m | (1 << 23)) << (e-1) if e else m)


def words(path):
    data = array('I', path.read_bytes())
    if data.itemsize != 4:
        raise ValueError('need 32-bit unsigned integers')
    if sys.byteorder != 'little':
        data.byteswap()
    return data


def census(folder, error):
    scene = json.loads((folder/'scene.json').read_text())
    if scene.get('instances') or scene.get('ellipses'):
        raise ValueError('screen requires expanded triangle packets')
    xyz = words(folder/scene.get('vertices', 'vertices.bin'))
    ids = words(folder/scene.get('indices', 'indices.bin'))
    num, den = error.as_integer_ratio()
    limit = ((num << 149)**2)//(den**2)
    transforms = list(product(permutations(range(3)), product((1, -1), repeat=3)))
    identity = transforms[0]

    def point(i):
        j = 8*ids[i]
        return tuple(coordinate(xyz[j+k]) for k in range(3))

    def match(a, b, count):
        x, y = point(a), point(b)
        choices = transforms
        for i in range(1, count):
            p = tuple(u-v for u, v in zip(point(a+i), x))
            q = tuple(u-v for u, v in zip(point(b+i), y))
            choices = [(perm, signs) for perm, signs in choices if sum(
                (signs[k]*p[perm[k]]-q[k])**2 for k in range(3)) <= limit]
            if not choices:
                return None
        return choices[0]

    prototypes = defaultdict(list)
    repeated = translated = saved = opaque = tries = 0
    for draw in scene['draws']:
        if scene['materials'][draw['material']].get('cutoff', -1) >= 0:
            continue
        count, start = draw['count'], draw['first']
        opaque += count//3
        for reference in prototypes[count]:
            tries += 1
            transform = match(reference, start, count)
            if transform is not None:
                repeated += 1
                translated += transform == identity
                saved += count//3
                break
        else:
            prototypes[count].append(start)
    return dict(scene=folder.name, error=error, opaque_triangles=opaque, comparisons=tries,
                repeats=repeated, translation_only=translated, reusable_triangles=saved,
                gross_index_bytes=12*saved, affine_bytes=48*repeated)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder', nargs='+', type=Path)
    p.add_argument('--error', type=float, default=0.)
    args = p.parse_args()
    if not math.isfinite(args.error) or args.error < 0:
        p.error('need finite nonnegative error')
    for path in args.folder:
        print(json.dumps(census(path, args.error)))
