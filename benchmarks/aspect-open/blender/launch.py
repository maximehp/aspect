"""Run in a fresh factory process. BLENDER names the executable."""
import os, sys, time, subprocess, tempfile
from pathlib import Path

if __name__ == '__main__':
    with tempfile.TemporaryDirectory(prefix='aspect-blender-') as tmp:
        args = sys.argv[1:]
        if not any(s == '--output' or s.startswith('--output=') for s in args):
            args.extend(['--output', str(Path(tmp)/'run')])
        cmd = [os.environ.get('BLENDER', 'blender'), '-b', '--factory-startup',
               '--disable-autoexec', '--python-exit-code', '2', '--python',
               str(Path(__file__).with_name('run.py')), '--', *args]
        raise SystemExit(subprocess.call(cmd, env=dict(os.environ, ASPECT_START=str(time.perf_counter()))))
