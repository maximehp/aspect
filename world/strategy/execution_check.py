"""Compare native frames under the original progressive trajectory."""
import sys
sys.dont_write_bytecode=True
import argparse,shutil,hashlib
from pathlib import Path
import execution as x
from execution import p,M,s,need,scratch
from payable import np,run
def main(d):
    t=argparse.ArgumentParser()
    t.add_argument('scene')
    t.add_argument('--packet',type=Path)
    t.add_argument('--groups',nargs='+',required=True,help='one or more quoted groups, reference first')
    t.add_argument('--table',type=Path,required=True)
    t.add_argument('--frames',type=int,default=2)
    t.add_argument('--seams',action='store_true',help='also measure two rows on both sides of every 240-row interior boundary')
    t.add_argument('--lanes',action='store_true')
    t.add_argument('--stages',action='store_true')
    a=t.parse_args();a.radius=1
    x.install();p.install()
    keys=list(dict.fromkeys(' '.join(a.groups).split()))
    track,xy=p.prepare(d,a,keys)
    n=a.frames
    rows={r.pop('mode'):r for r in run.read(a.table)} if a.table.exists() else {}
    for group in a.groups:
        for i,k in enumerate(group.split()):
            e=p.exe(d,k).parent
            if a.lanes or a.stages:
                import execution_counters as c
                stats=c.report(d,e,k,n,a.lanes)
                rows[k]=stats
                print(k,stats,flush=True);M.table(a.table,rows);continue
            out=d/'rgb'
            q=run.invoke(e/'world',d/'sphere',k,n,0,out,range(n),frames=d/'track.json')
            z=np.stack([q[j] for j in range(n)]).astype('i2')
            shutil.rmtree(out)
            if not i:ref=z
            error=z-ref
            raw=np.abs(error).max(3)
            peak=np.unravel_index(raw.argmax(),raw.shape)
            j,y,u=peak
            stats=dict(reference=group.split()[0],n=n,sha=hashlib.sha256(z.astype('u1')).hexdigest(),
                changed=np.count_nonzero(raw),above1=np.count_nonzero(raw>1),above8=np.count_nonzero(raw>8),
                peak=raw.max(),pose=j,x=u,y=y,was=str(ref[peak]),now=str(z[peak]),
                rms=round(np.sqrt(np.mean(error.astype('f4')**2)),6),
                temporal=round(np.sqrt(np.mean(np.diff(error,axis=0).astype('f4')**2)),6) if n>1 else '')
            if a.seams:
                ys=[j+dy for j in range(240,2160,240) for dy in (-2,-1,0,1)]
                seams=raw[:,ys]
                stats.update(seamPixels=seams.size,seamChanged=np.count_nonzero(seams),seamPeak=seams.max())
            rows[k]=stats
            print(k,stats,flush=True);M.table(a.table,rows)
if __name__=='__main__':raise SystemExit(scratch.managed(main))
