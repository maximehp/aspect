"""Run a command in its own process group and disposable working directory."""
import contextlib
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile


@contextlib.contextmanager
def interrupted():
    def stop(signum, frame):
        for s in signals:
            signal.signal(s, signal.SIG_IGN)
        raise KeyboardInterrupt
    signals = (signal.SIGHUP, signal.SIGTERM, signal.SIGINT)
    old = {s: signal.signal(s, stop) for s in signals}
    try:
        yield
    finally:
        for s, handler in old.items():
            signal.signal(s, handler)


def execute(cmd, t, cwd=None):
    env = dict(os.environ, ASPECT_SCRATCH=str(t), TMPDIR=str(t), TMP=str(t), TEMP=str(t),
               PYTHONDONTWRITEBYTECODE='1', PYTHON=sys.executable)
    with subprocess.Popen(cmd, env=env, cwd=cwd, start_new_session=True) as child:
        try:
            child.wait()
        except BaseException:
            try:
                os.killpg(child.pid, signal.SIGTERM)
                child.wait(timeout=2)
            except (ProcessLookupError, subprocess.TimeoutExpired):
                pass
            finally:
                try:
                    os.killpg(child.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            raise
        if child.returncode:
            raise subprocess.CalledProcessError(child.returncode, cmd)


def managed(run):
    try:
        with interrupted(), tempfile.TemporaryDirectory(prefix='aspect-check-') as tmp:
            run(Path(tmp).resolve())
    except KeyboardInterrupt:
        return 130
    except subprocess.CalledProcessError as e:
        return e.returncode if e.returncode > 0 else 128 - e.returncode
    except (OSError, ValueError) as e:
        print(e, file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    cmd = sys.argv[1:]
    here = cmd[:1] == ['--here']
    if here:
        cmd.pop(0)
    if not cmd:
        sys.exit('Supply a command with absolute input paths.')
    sys.exit(managed(lambda t: execute(cmd, t, cwd=None if here else t)))
