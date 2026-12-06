"""Recreate the two sweeps in order. Only compact tables leave scratch."""
import sys
sys.dont_write_bytecode=True
import argparse,shutil,subprocess
from pathlib import Path
import persistent,reach_summary
from moment import run,scratch,here,need,comparison

def prior(d):
    e=d/'engine';e.mkdir()
    src=run.WORLD/'engine'
    for k in run.files(src):shutil.copy2(src/k,e/k)
    persistent.prior_collective(e)
    need(comparison.fingerprint(run.files(e))=='65921d670f1053098581b82d2612ad7d356cc501d1fc7934620c267b8bbad5f9','unexpected engine')
    return e

def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('--check-source',action='store_true')
    p.add_argument('--packet',type=Path,help='optional local public Sponza import')
    p.add_argument('--plate',type=Path,help='optional destination PNG for physical detail comparison')
    a=p.parse_args()
    e=prior(d)
    if a.check_source:return
    def call(log,script,*args):
        path=d/(log+'.log')
        with path.open('w') as h:
            subprocess.run([sys.executable,here/('reach'+script+'.py'),'--src',e,*args],stdout=h,check=True)
        if not log.startswith(('cost','probe','om')):
            print(path.read_text(),flush=True)
    for s in ['town','second']:
        call(s,'',s,'--out',d/('reach_'+s+'.csv'))
        call('cost'+s,'_cost',s)
        call('probe'+s,'_probe',s)
        call('om'+s,'_probe',s,'--variants','p','pu')
        call('count'+s,'_compile',s,'--out',d,'--variants','j','c','s','p','pu','t','tr','trw')
        call('time'+s,'_frames',s)
        call('im'+s,'_frames',s,'--images','--variants','o','p','pu','t','tr','tb')
        call('a'+s,'_accuracy',s)
        call('w'+s,'_accuracy',s,'--variant','trw')
    for s in ['first','sponza']:
        call(s,'_external',s,'--out',d,*(['--packet',a.packet.resolve()] if s=='sponza' and a.packet else []))
    for s in ['town','second']:
        call('later'+s,'_frames',s,'--variants','o','t','tr','tb','trw')
        call('retry'+s,'_retry',s)
        call('wi'+s,'_frames',s,'--images','--variants','o','trw','p','pd')
    if a.plate:call('plate','_sites','--out',a.plate.resolve())
    reach_summary.main(d)
if __name__=='__main__':sys.exit(scratch.managed(main))
