"""Session-only cache of identical host builds, cleaned on all normal exits."""
import sys
sys.dont_write_bytecode=True
import shlex,subprocess,datetime
from jointopt import scratch
def batch(d):
    script='import spatialopt_batch as b,jointopt as j,sys;b.cache(j.Path(sys.argv.pop(1)));sys.exit(j.scratch.managed(j.main))'
    for line in sys.stdin:
        args=shlex.split(line,comments=True)
        if args:
            print(datetime.datetime.now().isoformat(),args,flush=True)
            rc=subprocess.run([sys.executable,'-B','-c',script,d,*args]).returncode
            print('status',rc,flush=True)
if __name__=='__main__':sys.exit(scratch.managed(batch))
