"""Reduce successful clearance_edge.py oracle/check stdout without saved captures."""
import csv,sys
from collections import defaultdict
def rows(source,oracle):
    data=defaultdict(lambda:defaultdict(lambda:[0,0,0]))
    images={}
    for line in source:
        a=line.split()
        if not a:continue
        if a[0]=='edge':
            _,s,k,i,*v=a
            data[s,k][int(i)]=list(map(int,v))
        elif a[0]=='difference' and a[3]=='pixels':
            images[a[1],a[2]]=a[-4:-2]
    if oracle:
        yield 'scene mode seed kind attempted completed actuallyOpen all short compact compactShort rigid rigidShort wrongAll wrongCompact wrongRigid'.split()
        for (s,k),v in data.items():
            if not v[5][1]:continue
            for n,seed in enumerate(['first','ideal','trimOnly']):
                for i,kind in enumerate(['firstOpen','otherOpen','dark','moved']):
                    a=6+19*n+3+i
                    t=v[a]
                    h=[v[a+4*j] for j in (1,2,3)]
                    yield [s,k,seed,kind,t[1],t[0],t[2],*[q[i] for q in h for i in (1,0)],*[q[2] for q in h]]
    else:
        yield 'scene mode changed peak hardware requests material tested positive displaced wrong conflict'.split()
        for (s,k),v in data.items():
            yield [s,k,*images[s,k],*v[0],v[1][1]+v[2][1],v[2][1],v[3][0],v[2][2],v[3][2]]
if __name__=='__main__':
    csv.writer(sys.stdout,lineterminator='\n').writerows(rows(sys.stdin,'--oracle' in sys.argv))
