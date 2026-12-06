"""Direct collective settlement of the three RGB systems in modal coordinates."""
import json
import sys
import resource
from pathlib import Path
from time import perf_counter
import numpy as np
from scipy.sparse import csr_matrix, diags, block_diag
from math import comb
from scipy.sparse.linalg import splu

def solve(directory):
    d = Path(directory)
    def read(name, dtype=np.float64):
        return np.fromfile(d / name, dtype=dtype)
    ptr = read('ptr', np.int32)
    n = len(ptr)-1
    k = csr_matrix((read('values'), read('columns', np.int32), ptr), shape=(n,n))
    link_info=None
    if (d/'links.json').exists():
        from near_links import inject
        k,link_info=inject(k,json.loads((d/'links.json').read_text()))
    starts, rows = json.loads((d/'basis.json').read_text())
    col = np.concatenate([np.arange(start,start+len(row)) for start,row in zip(starts,rows)]) if n else []
    basis = csr_matrix(([v for row in rows for v in row], col, np.cumsum([0]+[len(row) for row in rows])),shape=(n,n))
    rho=read('rho').reshape(n,3)
    b=rho*read('rhs').reshape(n,3)
    x=np.zeros_like(b)
    clock=perf_counter()
    defects=[]
    cfg=json.loads((d/'limit.json').read_text()) if (d/'limit.json').exists() else {'positive':False,'charts':[]}
    delta=None
    if cfg.get('changedBasis'):
        i,j,value=zip(*cfg['changedBasis'])
        delta=csr_matrix((value,(i,j)),shape=basis.shape)
        basis=basis+delta
    charts=cfg['charts']
    transforms={}
    for off,p in charts:
        if p in transforms:continue
        z=np.cos((np.arange(p+1)+.5)*np.pi/(p+1))
        t=(z+1)/2
        b1=np.column_stack([comb(p,i)*t**i*(1-t)**(p-i) for i in range(p+1)])
        v1=np.polynomial.chebyshev.chebvander(z,p)
        conversion=np.linalg.solve(b1,v1)[::-1]  # receiver nodes run from +1 toward -1
        transforms[p]=(np.kron(conversion,conversion),np.kron(v1,v1))
    active_counts=[];active_rows=[];mins=[];original_defects=[];passes=[]
    for c in range(3):
        transfer=diags(rho[:,c],shape=(n,n))@k
        active=set();use=basis;iterations=0;keep=np.ones(n)
        while True:
            m=(use-diags(keep,shape=(n,n))@transfer).tocsc()
            if n:x[:,c]=splu(m).solve(keep*b[:,c])
            new=set();lowest=0.
            for off,p in charts:
                controls=transforms[p][0]@x[off:off+(p+1)**2,c]
                lowest=min(lowest,float(min(controls)))
                new.update(off+j for j in np.flatnonzero(controls < -1e-12))
            iterations+=1
            if not cfg['positive'] or not (new-active):break
            active.update(new)
            # Replace only the failed Bernstein control equations. The other
            # receiver equations continue to enforce the physical balance.
            keep[list(active)]=0
            local=[]
            for off,p in charts:
                transform,original=transforms[p]
                clamp=keep[off:off+(p+1)**2]==0
                local.append(np.where(clamp[:,None],transform,original))
            use=block_diag(local,format='csr')
            if delta is not None:use=use+diags(keep)@delta
        defects.append(float(np.max(abs(m@x[:,c]-keep*b[:,c]),initial=0)))
        original_defects.append(float(np.max(abs((basis-transfer)@x[:,c]-b[:,c]),initial=0)))
        active_counts.append(sum(np.any(keep[off:off+(p+1)**2]==0) for off,p in charts).item() if charts else 0);active_rows.append(len(active));mins.append(lowest);passes.append(iterations)
    x.tofile(d/'coeff')
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(json.dumps(dict(analyticLinks=link_info,seconds=perf_counter()-clock,algebraicMaxResidual=defects,originalCollocationMaxResidual=original_defects,positiveCharts=active_counts,activeControls=active_rows,minimumBernsteinControl=mins,directSolvesPerChannel=passes,peakRSSBytes=rss if sys.platform=='darwin' else rss*1024)))

if __name__=='__main__':solve(sys.argv[1])
