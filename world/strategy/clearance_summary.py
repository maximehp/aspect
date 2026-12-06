"""Reduce successful clearance_run check output from stdin into small aggregates."""
import csv,sys
from collections import defaultdict

def rows(source,motion):
    checks=defaultdict(lambda:defaultdict(lambda:[0,0,0]))
    images={}
    for line in source:
        a=line.split()
        if not a:continue
        if a[0]=='bin':
            _,s,k,i,*xyz=a
            checks[s,k][int(i)]=list(map(int,xyz))
        if a[0]=='difference' and a[3]=='pixels':
            images[a[1],a[2]]=a[-4:-2]
    if motion:
        yield 'scene mode oldOpen oldClose liveOpen liveClose oldStale oldFalse oldGlobal oldBox oldLocal liveStale liveFalse liveGlobal liveBox liveLocal projectedTotal projectedCandidate projectedFalse projectedGlobal projectedBox projectedLocal projectedCenter guardedWrong'.split()
        for (s,k),a in checks.items():
            if not a[42][1]:continue
            fields=[a[i][1] for i in (43,44,50,51,46)]+[a[46][2],*[a[i][1] for i in (47,48,61,53)]]
            fields+=[a[53][2],*[a[i][1] for i in (54,55,62,9,16)],a[16][2],*[a[i][1] for i in (17,18,19,28)]]
            yield [s,k,*fields,sum(a[i][2] for i in (47,48,61,54,55,62,17,18,19))]
        return
    yield 'scene mode changed peak actualRays requests material attempted positive neighboring wrong extraOpen extraResolved extraWrong narrowOpen narrowResolved rejected startRadius startPlane endRadius endPlane conditional'.split()
    for (s,k),a in checks.items():
        yield [s,k,*images[s,k],*a[0],sum(a[i][1] for i in range(11,15)),a[15][1],a[15][0],
               sum(a[i][2] for i in range(11,15)),sum(a[i][0] for i in range(20,24)),
               sum(a[i][1] for i in range(21,24)),sum(a[i][2] for i in range(20,24)),
               a[25][0],a[25][2],*[a[i][0] for i in range(30,36)]]
if __name__=='__main__':
    csv.writer(sys.stdout,lineterminator='\n').writerows(rows(sys.stdin,'--motion' in sys.argv))
