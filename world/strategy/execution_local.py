"""Check one selected native location over both poses with explicit sphere CPU halves."""
import argparse,sys
from pathlib import Path
sys.dont_write_bytecode=True
import execution as x,survivor_images as si
from execution import p,scratch,M,need
def main(d):
    t=argparse.ArgumentParser(description=__doc__)
    t.add_argument('scene',choices=['town','second','sponza'])
    t.add_argument('x',type=int)
    t.add_argument('y',type=int)
    t.add_argument('--packet',type=Path)
    t.add_argument('--table',type=Path,required=True)
    a=t.parse_args()
    need(not a.table.exists() and 2<=a.x<3838 and 2<=a.y<2158,'fresh table and valid interior point required')
    a.radius=1
    x.install()
    p.install()
    p.prepare(d,a,[])
    u=max(2,min(3598,a.x-120));v=max(2,min(1918,a.y-120))
    ref=si.reference(d,a,(u,v),True)
    row=dict(scene=a.scene,x=a.x,y=a.y)
    for j,key in enumerate(('mean','half0','half1')):
        row[key]=' '.join(map(str,ref[:,j,a.y-v,a.x-u].astype(int).ravel()))
    M.table(a.table,{'cpu256':row})
if __name__=='__main__':raise SystemExit(scratch.managed(main))
