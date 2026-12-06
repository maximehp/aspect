"""Build the selected analytic control in scratch and stream native measurements."""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('engine', choices=['hybrid', 'conventional', 'hardware', 'truth-test'])
    parser.add_argument('args', nargs=argparse.REMAINDER)
    a = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='aspect-control-') as tmp:
        exe = Path(tmp)/'player'
        if a.engine == 'truth-test':
            subprocess.run(['clang++', '-std=c++17', '-O3', '-fobjc-arc', HERE/'truth-metal/run.mm',
                            '-framework', 'Foundation', '-framework', 'Metal', '-o', exe], check=True)
            subprocess.run([sys.executable, HERE/'truth-metal/check.py', '--exe', exe], check=True)
            return
        if a.engine == 'hardware':
            subprocess.run([sys.executable, HERE/'conventional/rt/build.py', exe], check=True)
        else:
            flags = ['-DCOMPETITOR'] if a.engine == 'conventional' else []
            subprocess.run(['sh', HERE/'metal/build.sh', exe, *flags], check=True)
        subprocess.run([exe, '--source', HERE/'metal', *a.args], check=True)


if __name__ == '__main__':
    main()
