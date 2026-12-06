"""Run the four public live comparisons sequentially and keep compact summaries."""
import argparse
import csv
import math
from pathlib import Path
import re
import subprocess
import sys


here = Path(__file__).resolve().parent
inputs = dict(first='a73eee917c75666d', town='0f2e5e18087f7438',
              second='1aca6a047410a956', sponza='8d7a6edff6bb7593')
rates = ('mean_ms fps after_first p50 p95 p99 update service launch_first RSS_MB '
         'device_MB build_ms run1 run2').split()
deltas = ('changed spatial motion tile motionTile crop cropMotion cropPeak peak pose y x').split()
fields = ['scene','method','build','packet','power',*rates,*('delta_'+k for k in deltas)]


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def records(scene, source):
    """Parse one complete invocation without keeping any frame logs or images."""
    packet, = re.findall(r'^packet \S+ False (\w+)', source, re.M)
    build, = re.findall(r'^engine (\w+) adapter ', source, re.M)
    frozen, = re.findall(r'^effective frozen (\w+)', source, re.M)
    require(packet.startswith(inputs[scene]) and frozen.startswith('8de637499cf6970e'),
            'packet or reference source changed')
    powers = re.findall(r"Now drawing from '([^']+)'", source)
    require(len(powers)==32, 'missing power endpoints')
    power = 'AC' if set(powers)=={'AC Power'} else 'other'
    rows = {}
    for line in source.splitlines():
        if line.startswith('rate '):
            _, method, *values = line.split()
            require(method not in rows and len(values)==len(rates), line)
            require(all(math.isfinite(float(v)) for v in values), line)
            rows[method] = dict(scene=scene, method=method, build=build, packet=packet,
                                power=power, **dict(zip(rates,values)))
        if line.startswith('live minus frozen '):
            method = line.split()[3]
            require('delta_peak' not in rows[method], line)
            values = re.findall(r'-?\d+(?:\.\d+)?(?:e[+-]?\d+)?',
                                line.split('changed pixels ',1)[1], re.I)
            require(len(values)==len(deltas), line)
            rows[method].update({'delta_'+k:v for k,v in zip(deltas,values)})
    require(set(rows)==set('0/16 36/16 44/16 45/16 46/16 0/64 36/64 46/64'.split()),
            'missing or extra configurations')
    for key,row in rows.items():
        require(('delta_peak' in row)==(key.split('/')[0] in {'0','36','46'}),
                'missing or unexpected image pair')
    return rows.values()


def prior(d):
    import persistent, reach_replay
    e = reach_replay.prior(d)
    persistent.host(e/'world')
    r = persistent.run
    r.put(e/'freeze.json',dict(source=r.files(e),binary=r.sha(e/'world')))
    return e


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('table', type=Path, help='new CSV path')
    p.add_argument('--scenes', nargs='+', choices=inputs, default=list(inputs))
    p.add_argument('--sponza-packet', type=Path, help='optional existing pinned conversion')
    p.add_argument('--previous', action='store_true', help='restore the measured pre-queue source in scratch')
    args = p.parse_args()
    require(len(set(args.scenes))==len(args.scenes), 'duplicate scene')
    if args.previous:
        from finite import scratch
        return scratch.managed(lambda d:measure(args, prior(d)))
    measure(args, None)


def measure(args, engine):
    with args.table.open('x', newline='') as output:
        table = csv.DictWriter(output, fieldnames=fields, lineterminator='\n')
        table.writeheader()
        for scene in args.scenes:
            cmd = [sys.executable, '-B', here/'external_ray.py', scene, '--action', 'current']
            if engine:
                cmd += ['--engine', engine]
            if scene=='sponza' and args.sponza_packet:
                cmd += ['--sponza-packet', args.sponza_packet]
            # The underlying worker already manages all build and capture
            # scratch. Forward errors and progress, parse stdout in memory.
            lines = []
            with subprocess.Popen(cmd, text=True, stdout=subprocess.PIPE) as proc:
                for line in proc.stdout:
                    lines.append(line)
                    if line.startswith(('packet ','engine ','start ','rate ','live minus frozen ')):
                        print(line.rstrip(), flush=True)
                require(proc.wait()==0, 'comparison failed for '+scene)
            table.writerows(records(scene,''.join(lines)))
            output.flush()


if __name__ == '__main__':
    sys.exit(main())
