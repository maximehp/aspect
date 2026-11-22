"""Independent finite segment tests of mutual visibility on curved reflectors."""
from pathlib import Path
from fractions import Fraction as Q
import argparse,json,runpy,time
from math import lcm
base=Path(__file__).resolve().parents[1]
s=runpy.run_path(base/'research/lighting/native-visibility.py')
g=s['geo'];dom=s['domain']
I=[[1,0,0],[0,1,0],[0,0,1]]

def sphere(center,r):
    den=lcm(*(Q(x).denominator for x in [*center,r]))
    return dict(core=[0]*3,rows=[[*(den*y for y in axis),-int(Q(x)*den)] for axis,x in zip(I,center)],radius=int(den*Q(r)))
def example(shift):
    body=dict(center=[0,0,0],radius=1,halfSize=[1]*3,axes=I,dual=I)
    sphere0=sphere([Q(3,8)+shift,Q(1,4),2],Q(3,8))
    ports=[dict(p=[0,0,3],n=[0,0,-1],cones=[],blockers=[0]),dict(p=['5/4','1/8',3],n=[0,0,-1],cones=[],blockers=[0])]
    return dict(body=body,ports=ports,source='reflecting sphere'),[sphere0]
def hom(P):
    w=lcm(*(x.denominator for x in P))
    return [*(int(x*w) for x in P),w]
def member(intervals,x):
    return any(l<x<r for l,r in intervals)
def at_base(bands,y):
    yy=dom['rational_root'](y)
    for lo,hi,spans in bands:
        if lo<yy<hi:
            def root(b):return next(r for r,label in dom['section'](b[0],y) if label==b)
            return [(root(l),root(r)) for l,r in spans]
    return []
def at_joint(bands,forms,y):
    yy=dom['rational_root'](y)
    for lo,hi,spans in bands:
        if lo<yy<hi:
            def root(b):
                k,i=b
                return sorted(set(dom['events'](s['ints'](s['restrict'](forms[k],y)))))[i]
            return [(root(l),root(r)) for l,r in spans]
    return []
def check(case,solids,a,b,signs,full=True):
    x,y=[case['ports'][k] for k in (a,b)];chart=next(c for c in g['charts'](case['body']) if tuple(c[0])==tuple(signs))
    law=g['chart_law'](chart,x['p'],y['p'],y['n'],x['cones']+y['cones'],peer_normal=x['n'])
    if not law:return None
    constraints={(i,tuple(e['p'])) for e in (x,y) for i in e['blockers']}
    limit=g['bounds'](law[0],chart[-2])
    shadow=[s['prepare'](solids[i],p,chart,limit) for i,p in constraints]
    if not any(k for k,_,_ in shadow):return None
    probes=[Q(i,53) for i in range(1,14)]
    hasLight=hasShadow=False
    for ht in probes:
        for l,r in at_base(law[0],ht):
            # A proof of a regular non-empty interval, used only to select tests.
            visible=s['fibers'](shadow,ht,l,r)
            hasLight|=bool(visible);hasShadow|=visible!=[(l,r)]
    if not (hasLight and hasShadow):return None
    if not full:return True
    start=time.perf_counter();joint,forms,stats=s['union_arrangement'](law,shadow);secs=time.perf_counter()-start
    zero=lit=checks=nonlinear=0
    for lo,hi,spans in joint:
        for l,r in spans:
            for key,index in (l,r):
                nonlinear=max(nonlinear,int(forms[key].total_degree()))
    for ht in probes:
        before=at_base(law[0],ht)
        if not before:continue
        after=at_joint(joint,forms,ht)
        for l,r in before:
            intervals=s['fibers'](shadow,ht,l,r)
            # Split at the union of all boundaries (independent of chart
            # parameterization) to check arbitrarily narrow visible openings.
            cuts=sorted({l,r}|{k for v in after+intervals for k in v if l<k<r})
            for lo,hi in zip(cuts,cuts[1:]):
                t=dom['separating'](lo,hi);tt=dom['rational_root'](t)
                pred=member(after,tt);assert pred==member(intervals,tt)
                _,Y,W,*_=chart
                uv=[g['rational'](q) for q in [t,ht]]
                pos=hom([Q(str(f(*uv)/W(*uv))) for f in Y])
                blocked=any(dom['blocked'](dom['make_leg'](solids[i],hom(list(map(Q,eye))),[pos]*3),0,0) for i,eye in constraints)
                assert pred== (not blocked),(case['source'],signs,ht,t,pred,blocked)
                checks+=1;lit+=pred;zero+=not pred
    assert lit and zero
    return dict(source=case['source'],first=x['p'],second=y['p'],firstNormal=x['n'],secondNormal=y['n'],signs=signs,occluderLegs=len(shadow),activeDegree=nonlinear,visibleBands=len(joint),seconds=secs,lit=lit,blocked=zero,exactChecks=checks,**stats)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('native',type=Path,nargs='?');p.add_argument('--curved',action='store_true');p.add_argument('--case',type=int,default=0);p.add_argument('--ports',type=int,nargs=2);p.add_argument('--signs',type=int,nargs=3);args=p.parse_args()
    if args.native:
        d=json.loads(args.native.read_text());case=d['cases'][args.case];solids=d['solids'];out=[]
        pairs=[args.ports] if args.ports else [(p['a'],p['b']) for p in case['pairs'] if p['status']=='mutual native visibility required']
        for a,b in pairs:
            for chart in g['charts'](case['body']):
                if args.signs and list(chart[0])!=args.signs:continue
                if args.curved and sum(bool(x) for x in chart[0])<2:continue
                row=check(case,solids,a,b,chart[0])
                if row and (not args.curved or row['activeDegree']>2):
                    out.append(row);break
            if out:break
    else:
        out=[]
        for shift in [Q(0),Q(1,8)]:
            case,solids=example(shift)
            row=check(case,solids,0,1,[1,1,1])
            if not row:raise ValueError('No partial shadow on the sphere fixture')
            out.append(row)
    print(json.dumps(out,indent=2))
    if not out:raise SystemExit(1)
