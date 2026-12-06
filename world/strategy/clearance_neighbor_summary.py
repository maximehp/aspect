"""Aggregate endpoint check and split diagnostics on stdin."""
import csv,sys
from collections import defaultdict

def rows(source):
    digests=defaultdict(list)
    bins={}
    images={}
    stages={}
    for line in source:
        a=line.split()
        if not a:continue
        key=tuple(a[1:3])
        if a[0]=='digest':digests[key].append(a[3:])
        if a[0]=='neighbor':bins[key,int(a[3])]=a[4:]
        if a[0]=='difference' and a[3]=='pixels':images[key]=a[-4:-2]
        if a[0]=='extra':stages[key]=a[3:]
    yield 'scene mode sameInputs sameBinary sameResponse pixels peak participating withOpen selected completed captureCameraGPU chooseGPU buildGPU readGPU'.split()
    for (s,k),q in digests.items():
        ref=digests[s,'independent']
        assert len(q)==len(ref)==2
        same=[int(all(x[j]==y[j] for x,y in zip(q,ref))) for j in (0,1,2)]
        totals=map(sum,zip(*[list(map(int,x[3:])) for x in q]))
        yield [s,k,*same,*images[s,k],*totals,*stages.get((s,k),['']*4)]
    yield 'scene mode subset queries open approved wrong coincident weight servedWeight'.split()
    names='seed neighbors fromSparse darkTarget sparseTarget below.001 .001to.01 .01to.1 beyond sparseBoth dark64 sparse64 fromSparse64'.split()
    for ((s,k),i),v in bins.items():
        if k in ('audit','checkFixed'):yield [s,k,names[i],*v]

if __name__=='__main__':
    body=False
    out=csv.writer(sys.stdout,lineterminator='\n')
    for row in rows(sys.stdin):
        if row[2]=='subset':body=True
        if body==('--bins' in sys.argv):out.writerow(row)
