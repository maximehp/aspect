"""Run current World checks in disposable storage."""
import argparse, sys
from pathlib import Path

sys.dont_write_bytecode=True
from scratch import execute, managed

HERE=Path(__file__).resolve().parent

def main(default=None):
    p=argparse.ArgumentParser(description=__doc__)
    if default is None:
        p.add_argument('action',choices=['check','time','full'],nargs='?',default='check')
    p.add_argument('--world',choices=['first','second','fixture','jump'],default=None)
    p.add_argument('--mode',action='append',help='repeat to select exact-check modes')
    p.add_argument('--extended',action='store_true')
    a=p.parse_args()
    action=default or a.action
    if action!='check' and (a.mode or a.extended):
        p.error('--mode and --extended apply to check only')
    if action=='full' and a.world is not None:
        p.error('full always runs both externally authored interiors')
    a.world=a.world or ('fixture' if action=='check' else 'first')
    if action!='check' and a.world in ('fixture','jump'):
        p.error('synthetic fixtures support isolated correctness checks only')
    def run(t):
        cmd=[sys.executable,'-B',HERE/'worker.py',action,t,a.world]
        if a.extended: cmd.append('--extended')
        for k in a.mode or []: cmd+=['--mode',k]
        execute(cmd,t)
    return managed(run)

if __name__=='__main__':
    sys.exit(main())
