"""Extend explicit sphere comparisons with known moving defects."""
from pathlib import Path
import sys
from payable import run,M,np
import payable_images
def main(d):
    # Always retain a same-estimator comparator for schedule changes.
    arg=sys.argv.index('--modes')+1
    modes=sys.argv[arg].split()
    if 'X256' in modes and '_256' not in modes:sys.argv[arg]='_256 '+sys.argv[arg]
    old=run.invoke
    destinations={}
    pending={}
    pairs={'o256':'O256','X1024':'R1024','X256':'_256'}
    parity={}
    sitefile=Path(sys.argv[sys.argv.index('--table')+1]).with_suffix('.sites.csv')
    def read(exe,scene,k,*args,**kw):
        q=old(exe,scene,k,*args,**kw)
        if k in pairs.values():pending[k]=np.stack([q[i] for i in range(2)]).astype('i2')
        if k in pairs and pairs[k] in pending:
            delta=np.stack([q[i] for i in range(2)])-pending.pop(pairs[k])
            peak=np.abs(delta).max(axis=3)
            j,y,x=np.unravel_index(peak.argmax(),peak.shape)
            parity[k]=dict(previous=pairs[k],changed=np.count_nonzero(peak),above1=np.count_nonzero(peak>1),
                peak=peak.max(),j=j,x=x,y=y,motionPeak=np.abs(delta[1]-delta[0]).max(),
                rms=round(float(np.mean(delta.astype('f8')**2)**.5),6))
            M.table(sitefile.with_name(sitefile.name.removesuffix('.sites.csv')+'.pair.csv'),parity)
        if sys.argv[1]=='second':
            sites=((1245,354),(3019,777),(757,147),(3375,236),(3367,1147))
            destinations[k]={f'x{x}y{y}':' '.join(map(str,np.r_[q[0][y,x],q[1][y,x]].astype(int))) for x,y in sites}
            M.table(sitefile,destinations)
        return q
    run.invoke=read
    return payable_images.main(d)
