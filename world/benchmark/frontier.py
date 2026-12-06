"""Discrete quality ceilings and frame budgets. Never issues an acceptance verdict."""
import argparse
import csv
from dataclasses import dataclass
import json
import math
from pathlib import Path


STUDY = Path(__file__).resolve().parents[1] / 'strategy'
SIDES = ('aspect', 'control')


def checked(condition, reason):
    if not condition:
        raise ValueError(reason)


def vector(values):
    v = tuple(map(float, values))
    checked(v and all(math.isfinite(x) and x >= 0 for x in v), 'invalid error vector')
    return v


def within(x, y):
    return len(x) == len(y) and all(a <= b for a, b in zip(x, y))


@dataclass(frozen=True)
class Point:
    mode: str
    side: str
    best: float
    mean: float
    slow: float
    lo: tuple
    hi: tuple

    def __post_init__(self):
        checked(self.mode.strip() and self.side in SIDES, 'invalid mode or side')
        checked(0 < self.best <= self.mean <= self.slow < math.inf, 'invalid timing range')
        checked(within(vector(self.lo), vector(self.hi)), 'inverted quality bounds')


def read(path):
    with path.open(newline='') as f:
        rows = list(csv.DictReader(f))
    checked(rows, f'empty {path}')
    return rows


def town():
    """Native 64-pose study only. Exclude direct, which switches off diffuse return."""
    physical = [p+'_'+m for p in ('smooth','jump') for m in ('rgb','change','tile','change_tile')]
    fields = ['phys_'+m for m in physical]
    percept = ('mean','p99','worst_tile')
    flip = {}
    for row in read(STUDY/'town_flip.csv'):
        key = row['mode'], row['pair']
        checked(key not in flip, 'duplicate perceptual row')
        flip[key] = row
    fields += ['percept_'+p+'_'+m for p in ('smooth','jump') for m in percept]
    rows = read(STUDY/'town.csv')
    sides = dict.fromkeys(('default','O1','small','large','hard'), 'aspect')
    sides.update(dict.fromkeys(('fast','quality','indirect'), 'control'))
    checked({r['mode'] for r in rows} == set(sides) | {'direct'}, 'review changed Town configuration set')
    for row in rows:
        k = row['mode']
        if k == 'direct':
            continue
        row['side'] = sides[k]
        row.update({'phys_'+m:row[m] for m in physical})
        for p in ('smooth','jump'):
            for m in percept:
                row['percept_'+p+'_'+m] = flip[k,p][m]
    return fields, [r for r in rows if r['mode'] != 'direct']


def load(path=None):
    if path:
        rows = read(path)
        fields = [k for k in rows[0] if k.startswith(('phys_','percept_'))]
    else:
        fields, rows = town()
    checked(all(any(k.startswith(prefix) for k in fields) for prefix in ('phys_', 'percept_')),
            'require both physical-reference and perceptual errors')
    bounded = any(k.startswith(('lower_', 'upper_')) for k in rows[0])
    points = []
    for r in rows:
        mid = vector(r[k] for k in fields)
        lo, hi = (vector(r[p+k] for k in fields) for p in ('lower_', 'upper_')) if bounded else (mid,mid)
        checked(within(lo,mid) and within(mid,hi), 'central estimate outside limits')
        points.append(Point(r['mode'],r['side'],float(r['best_ms']),float(r['mean_ms']),
                            float(r['slowest_ms']),lo,hi))
    checked(len({p.mode for p in points}) == len(points), 'use distinct mode names')
    checked({p.side for p in points} == set(SIDES), 'missing comparison side')
    return fields, points, bounded


def fastest(points):
    if not points:
        return None
    mean = min(p.mean for p in points)
    return dict(modes=[p.mode for p in points if p.mean == mean],ms=mean,fps=1000/mean,
                best=min(p.best for p in points),slow=min(p.slow for p in points))


def compare(points, cap, floor=None):
    choices = {s:fastest([p for p in points if p.side == s and within(p.hi,cap)
                           and (floor is None or within(floor,p.lo))]) for s in SIDES}
    a,b = (choices[s] for s in SIDES)
    ratios = None if not (a and b) else [b['best']/a['slow'],b['ms']/a['ms'],b['slow']/a['best']]
    return dict(floor=floor,cap=cap,**choices,control_over_aspect=ratios)


def thresholds(points):
    # Tightening any feasible ceiling to the larger error in each component
    # of its two winners retains both. Individual vectors expose unpaired gaps.
    caps = {p.hi for p in points}
    caps.update(tuple(map(max,a.hi,b.hi)) for a in points if a.side=='aspect'
                for b in points if b.side=='control')
    return [compare(points,t) for t in sorted(caps)]


def budgets(points):
    # Return every non-dominated quality vector on each side. Never splice
    # together per-axis minima from configurations that cannot coexist.
    out = []
    for t in sorted({p.mean for p in points}):
        row = dict(ms=t,fps=1000/t)
        for s in SIDES:
            feasible = [p for p in points if p.side == s and p.mean <= t]
            row[s] = [p.mode for p in feasible if not any(
                within(q.hi,p.hi) and q.hi!=p.hi for q in feasible)]
        out.append(row)
    return out


def bands(fields, points, targets):
    rows = []
    for label,t in targets.items():
        checked(t.keys() in ({'upper'}, {'upper','lower'}), 'supply upper and optionally lower')
        for v in t.values():
            checked(set(v)==set(fields),'target must include every error dimension')
        cap = vector(t['upper'][k] for k in fields)
        floor = vector(t['lower'][k] for k in fields) if 'lower' in t else None
        checked(floor is None or within(floor,cap),'inverted band')
        rows.append(dict(label=label, ceiling=compare(points,cap),
                         band=compare(points,cap,floor) if floor is not None else None))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv',type=Path,help='one matched workload, defaults to Truck Town')
    parser.add_argument('--targets',type=Path,help='JSON of named, predeclared limits')
    args = parser.parse_args()
    fields,points,bounded = load(args.csv)
    target = bands(fields,points,json.loads(args.targets.read_text())) if args.targets else []
    print(json.dumps(dict(status='descriptive only; review comparability and equivalence separately',
                          quality='supplied intervals' if bounded else 'point estimates only',
                          dimensions=fields, points=[dict(**vars(p),fps=1000/p.mean) for p in points],
                          ceilings=thresholds(points),cost_budgets=budgets(points),targets=target),
                     allow_nan=False,indent=2))


if __name__ == '__main__':
    main()
