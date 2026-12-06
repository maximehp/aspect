"""Disposable native camera ablations. Never use an incomplete shader for a quality comparison."""
import argparse
import csv
from pathlib import Path
import shutil
import statistics
import sys

here = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(here.parent / 'benchmark'))
from scratch import execute, managed


def main(tmp):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('scene', type=Path)
    p.add_argument('--count', type=int, default=32)
    args = p.parse_args()
    if args.count < 2:
        raise ValueError('need at least two poses')
    for src in [*here.glob('*.h'), *here.glob('*.metal'), here/'world.mm', here/'build.sh']:
        shutil.copyfile(src, tmp/src.name)
    execute(['sh', str(tmp/'build.sh')], tmp)
    shader = tmp/'world.metal'
    source = shader.read_text()
    start = source.index('fragment float4 shade(')
    for label, before, expr in [
        ('full', '', ''),
        ('solid', 'float2 o=float2(0.5f)', 'float4(v.n,1)'),
        ('cutout', 'float2 props=mr.sample', 'float4(c,1)'),
        ('material', 'float nv=max(dot(N,V)', 'float4(N*r,m)'),
    ]:
        i = source.index(before, start)
        shader.write_text(source[:i]+'return '+expr+';\n    '+source[i:] if expr else source)
        out = tmp/label
        execute([str(tmp/'world'), '--legacy-packet','--scene', str(args.scene.resolve()), '--out', str(out),
                 '--count', str(args.count), '--stages', '--reflect', '--normals',
                 '--glass', '--query-maps', '--specialize-camera'], tmp)
        with (out/'frames.csv').open() as f:
            rows = list(csv.DictReader(f))[1:]
        avg = lambda key: statistics.mean(float(row[key]) for row in rows)
        print(label, 'mean camera GPU ms excluding first', round(avg('gpu_ms'), 4),
              'mean submitted across passes', round(avg('triangles')), flush=True)
    print('Diagnostic camera clocks only. No corresponding Godot split or physical comparison '
          'for incomplete shaders. Compare full native World and Godot throughput, earlier '
          'Aspect, fidelity and uncertainty in world/RESULTS.md. Refresh if configuration differs.')


if __name__ == '__main__':
    sys.exit(managed(main))
