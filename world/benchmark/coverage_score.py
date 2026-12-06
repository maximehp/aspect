"""Count joint wins after manual review under the comparison protocol."""
import csv
import math
from pathlib import Path
import sys


def count(roster):
    seen = set()
    wins = [0, 0]
    for row in roster:
        name = row['environment'].strip().casefold()
        status = row['status']
        if not name or name in seen or not row['evidence'].strip() or not row['reason'].strip():
            raise ValueError(f'unsourced, unnamed or duplicate environment {name!r}')
        seen.add(name)
        if status in ('loss', 'missing', 'unsupported', 'unverified'):
            continue
        if status != 'verified':
            raise ValueError(f'unknown status {status}')
        ratio = float(row['ratio'])
        if not math.isfinite(ratio) or ratio <= 0:
            raise ValueError(f'invalid ratio for {name}')
        for i, floor in enumerate((3, 5)):
            wins[i] += ratio >= floor
    if not seen:
        raise ValueError('empty roster')
    return len(seen), *wins


if __name__ == '__main__':
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name('roster.csv')
    with path.open(newline='', encoding='utf8') as f:
        total, low, high = count(csv.DictReader(f))
    for floor, n in ((3, low), (5, high)):
        print(f'At least {floor}x and reviewed higher accuracy: {n}/{total}, '
              f'roster majority {"demonstrated" if 2*n > total else "unproven"}')
