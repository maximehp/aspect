"""Reduce disposable reach experiment tables and stdout to reusable aggregates."""
import sys,csv
from pathlib import Path
from collections import defaultdict
import numpy as np

def write(path,rows):
    with Path(path).open('w',newline='') as h:
        w=csv.DictWriter(h,rows[0].keys(),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def lines(d,k,tag):
    for line in (d/(k+'.log')).read_text().splitlines():
        if line.startswith(tag+' '):yield line.split()[1:]
def main(d):
    details=[];variants=[];work=[];probe=[];timing=[]
    for s in ['town','second','first','sponza']:
        pair=s in ('town','second')
        for k in (['o','j','c','s','p','pu','t','tr','trw'] if pair else ['o','p','tr']):
            p=d/(('reach_'+s if pair and k=='o' else s+'_'+k)+'.csv')
            t=defaultdict(int)
            for r in csv.DictReader(p.open()):
                if r['reason']=='other':r['reason']='visits_incomplete'
                if k=='o':details.append(r)
                n=int(r['requests']);g=r['reason']
                for field in ['requests','rays','material']:t[field]+=int(r[field])
                t[g]+=n
                if g=='complete' and int(r['gate'])==0:t['admitted']+=n
            variants.append(dict(scene=s,mode=k,**{j:t[j] for j in 'requests rays material dark moment_full moment_partial clear complete admitted residual'.split()}))
        if not pair:continue
        # Count the first 11 records by class. Each affected reader votes
        # once in each of the five histograms.
        prefix=np.zeros((5,16),dtype=np.int64)
        for _,pose,k,n,*_ in lines(d,'cost'+s,'prefix'):
            i,j=divmod(int(k)-3700,16)
            if 0<=i<5:prefix[i,j]+=int(n)
        overflow=sum(int(r['requests']) for r in details if r['scene']==s and r['reason']=='records')
        if not (prefix.sum(1)==overflow).all() or (prefix@np.arange(16)).sum()!=11*overflow:
            raise ValueError('overflow histogram does not reconcile')
        print(s,'mean first eleven records',(prefix@np.arange(16))/overflow)
        for _,k,mean,*q in lines(d,'cost'+s,'skip'):
            x=np.array(q,float)
            work.append(dict(scene=s,skip=k,mean_ms=mean,min_ms=x.min(),max_ms=x.max(),stdev_across_pairs=np.std(x.reshape(-1,2).mean(1)).round(4)))
        for mode,name in [('o','probe'),('p','om'),('pu','om')]:
            totals=defaultdict(lambda:np.zeros(8,dtype='int64'))
            for _,m,pose,k,n,b,c in lines(d,name+s,'probe'):
                k,n,b,c=map(int,[k,n,b,c])
                if mode!=m or k>=4000:continue
                idx,sub=divmod(k-3600,24);g,j=divmod(sub,12)
                t=totals[idx,g]
                if j<4:t[j]+=n;t[6]+=b;t[7]+=c
                else:t[4]+=n
            for (group,passes),t in sorted(totals.items()):
                probe.append(dict(scene=s,mode=mode,group=group,passes=passes,dark=t[0],clear=t[1],thin=t[2],other_mixed=t[3],mixed_after_horizon=t[4],wrong=t[6],predicted=t[7]))
        for series in ['time','later']:
            if not (d/(series+s+'.log')).exists():continue
            for _,k,*v in lines(d,series+s,'times'):
                timing.append(dict(scene=s,series=series,mode=k,**dict(zip('ms fps p50 p95 pass1 pass2 gpu update startup metalMB rssMB assembly'.split(),v))))
    for suffix,rows in [('census',details),('variants',variants),('cost',work),('probe',probe),('times',timing)]:
        write('reach_'+suffix+'.csv',rows)
if __name__=='__main__':main(Path(sys.argv[1]))
