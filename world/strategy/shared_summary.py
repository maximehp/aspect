"""Reduce shared_run stdout. Feed the successful outputs for one sweep on stdin."""
import argparse,csv,sys
from collections import defaultdict

def reduce(lines,what):
    rows=defaultdict(lambda:defaultdict(lambda:[0,0,0]))
    for line in lines:
        fields=line.split()
        if len(fields)<4:continue
        t,s,k,*v=fields
        if t not in ('pass','clock','stage','audit','difference','walk'):continue
        a=rows[s,k]
        if t=='audit':a[int(v[0])]=list(map(int,v[1:]))
        elif t=='pass':
            if v[2]!=v[3]:raise ValueError('power changed')
            a[int(v[0])-2]=float(v[1]);a['power']=v[2]
        elif t=='difference':
            a['imageAudit' if v[0]=='audit' else 'image']=int(v[-4])
        else:a[t]=list(map(float,v))
    def timed(a):
        yield a['power']
        yield from (round(x,3) for x in [a[-2],a[-1],*a['clock']])
    def checked(a):
        # x = disagreements, y = directions, z = actual openings
        def sumBins(bins,j):return sum(a[i][j] for i in bins)
        yield from map(int,a['walk'])
        yield from a[0]
        yield from (a[17][1],a[18][1],a[16][1],a[16][2],a[19][1])
        yield sumBins(range(16,22),0)
        yield from (a[33][1],a[34][1],a[32][2],sumBins(range(32,38),0))
        yield from (sumBins(range(46,58),1),sumBins([47,48,50,51,53,54,56,57],1),sumBins(range(46,58),0))
        yield from (a[23][1],a[24][1],a[25][1],a[24][0],a[25][0]-a[25][2])
        yield a['image'];yield a['imageAudit']
    data={
        'clock':('power forward reverse meanMs FPS p50 p95 gpu update startup metalMB rssMB assembly',timed),
        'stage':('ownerGPU gridGPU readerGPU firstGrid laterGrid',lambda a:(round(x,3) for x in a['stage'])),
        'walk':('cells visits folds saturated capped unknown dark held rays requests material open blocked unresolved missedOpen lostPrefix wrong extraOpen extraBlocked extraMissedOpen extraWrong contactTests contactDecisions contactWrong issueGained issueRemoved issueMixed savedInRemoved savedInMixed rgbChanged auditChanged',checked)}
    header,emit=data[what]
    yield ['scene','mode',*header.split()]
    for (s,k),a in rows.items():
        if what in a:yield [s,k,*emit(a)]

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('what',choices=('clock','walk','stage'))
    p.add_argument('--series')
    p.add_argument('--append',action='store_true',help='omit header')
    a=p.parse_args()
    out=csv.writer(sys.stdout,lineterminator='\n')
    for i,row in enumerate(reduce(sys.stdin,a.what)):
        if i==0 and a.append:continue
        if a.series:row.insert(0,a.series if i else 'series')
        out.writerow(row)
