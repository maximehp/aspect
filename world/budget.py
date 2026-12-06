"""Check retained research against 2 decimal GB using current checkout bytes."""
import argparse
import os
from pathlib import Path
import stat
import sys

ROOT = Path(__file__).absolute().parent.parent
LIMIT = 2_000_000_000
# Never descend into private storage. Count source and docs conservatively.
SKIP = {'.git', 'node_modules', '.idea',
        'benchmarks/aspect-world/assets/reserve.json'}
INPUTS = {'assets/imports', 'assets/lighting', 'assets/ltc', 'assets/pool',
          'benchmarks/aspect-open/scenes',
          'benchmarks/pool-release-operator.bin.gz', 'benchmarks/pool-wave-operator.bin.gz',
          *('benchmarks/aspect-world/assets/' + s for s in ('first','second','town_view','source'))}

def measure(root):
    seen = set()
    def visit(path, relative):
        if relative in SKIP or relative in INPUTS:
            return 0
        s = path.lstat()
        if stat.S_ISDIR(s.st_mode):
            return sum(visit(p, os.path.join(relative,p.name)) for p in path.iterdir())
        key = (s.st_dev, s.st_ino)
        if not stat.S_ISREG(s.st_mode) or key in seen:
            return 0
        seen.add(key)
        return s.st_size
    return visit(root,'')

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--additional',type=int,default=0,help='planned retained bytes')
    args = parser.parse_args()
    if args.additional < 0:
        parser.error('additional bytes must be nonnegative')
    try:
        current = measure(ROOT)
    except OSError as e:
        print(f'Cannot verify checkout size. {e}',file=sys.stderr)
        return 2
    remaining = LIMIT - current - args.additional
    print(f'{current:,} retained bytes + {args.additional:,} planned, limit {LIMIT:,}. '
          f'{abs(remaining):,} bytes {"over" if remaining < 0 else "available"}.')
    return int(remaining < 0)

if __name__ == '__main__':
    sys.exit(main())
