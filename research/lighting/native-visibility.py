"""Exact finite-segment incidence pulled back to a rational native source chart.

Each alternative asserts that a point of the segment is within the physical
radius of one feature of the convex core. Its free coordinates must lie on
that feature. The inequalities have degree at most four on native charts.
"""
from itertools import product
from fractions import Fraction as Q
from math import lcm
from pathlib import Path
import runpy
from flint import fmpq_poly
geo=runpy.run_path(Path(__file__).with_name('native-source.py'))
R,u,v=geo['ring'],geo['u'],geo['v']
domain=geo['domain']
Qf=geo['rational']

def prepare(body,eye,chart,limits=None):
    _,Y,W,_,_,_,extent,_=chart
    if limits is None:limits=((Q(0),extent),(Q(0),Q(1,4)))
    rows=[tuple(map(int,row)) for row in body['rows']]
    center=[sum(a*Q(b) for a,b in zip(row,[*eye,1])) for row in rows]
    end=[sum(a*b for a,b in zip(row,[*Y,W])) for row in rows]
    d=[y-Qf(c)*W for y,c in zip(end,center)]
    h=list(map(int,body['core']));rad=int(body['radius'])
    if rad<=0: raise ValueError('Expected a native positive-radius solid')
    if sum(max(0,abs(x)-c)**2 for x,c in zip(center,h))<rad*rad:return [()],{},{}
    clauses=[];polys={};switches={}
    def condition(poly,strict=False):
        # These certificates are for positive-area transport. On an open
        # sign cell a nonconstant polynomial vanishes on a null set only.
        if not poly:return False if strict else True
        (a,b),(c,e)=limits
        p=poly.compose(u+Qf(a),v+Qf(c)) if a or c else poly
        lo,hi=geo['extent'](p,b-a,e-c)
        if lo>=0:return True
        if hi<=0:return False
        mon=poly/poly.leading_coefficient()
        key=tuple((tuple(k),int(z.p),int(z.q)) for k,z in mon.to_dict().items())
        polys[key]=mon
        return (key,1 if poly.leading_coefficient()>0 else -1)
    def add(conditions, event=None, nearest=()):
        terms=[]
        for f,strict in conditions:
            q=condition(f,strict)
            if q is False:return
            if q is not True:terms.append(q)
        clauses.append(tuple(terms))
        # A change of the union requires a tangent chord or an endpoint
        # contact. Feature transitions away from the radius are interior.
        # Entirely tangent charts retain all guards of their alternatives.
        if event is None or not event or eye_touch:
            for k,_ in terms:switches[k]=polys[k]
        elif all(condition(f) is not False for f in nearest):
            q=condition(event)
            if not isinstance(q,bool):switches[q[0]]=polys[q[0]]
    eye_touch=sum(max(0,abs(x)-c)**2 for x,c in zip(center,h))==rad*rad
    for features in product(*[(-1,None,1) if k else (0,) for k in h]):
        fixed=[k for k,x in enumerate(features) if x is not None]
        free=[k for k,x in enumerate(features) if x is None]
        e=[Qf(center[k]-features[k]*h[k]) for k in fixed]
        E=[end[k]-features[k]*h[k]*W for k in fixed]
        # Endpoint strictly inside the radius implies an open blocked segment.
        slabs=[(h[k]*W+sg*end[k],False) for k in free for sg in (-1,1)]
        at_end=(rad*W)**2-sum((z*z for z in E),0*W)
        add([(at_end,True),*slabs],at_end,[features[k]*end[k]-h[k]*W for k in fixed if h[k]])
        if () in clauses:return [()],{},{}
        A=sum((d[k]**2 for k in fixed),0*W)
        B=sum((c*d[k] for c,k in zip(e,fixed)),0*W)
        C=sum(z*z for z in e)-rad**2
        if A:
            # At the interior stationary point t=-BW/A all free coordinates
            # must be within the core slab. Equality tangencies are opaque.
            args=[(-B,True),(A+B*W,True),(B*B-C*A,False)]
            for k in free:
                for sg in (-1,1):
                    args.append((Qf(h[k]+sg*center[k])*A-sg*B*d[k],False))
            add(args,B*B-C*A,[features[k]*(Qf(center[k])*A-B*d[k])-h[k]*A for k in fixed if h[k]])
        elif C<=0:
            # A segment parallel to an entire feature can meet its extrusion.
            constraints=[(h[k]+sg*center[k],h[k]*W+sg*end[k]) for k in free for sg in (-1,1)]
            args=[(y,x<0) for x,y in constraints if x<=0]
            args.extend((Qf(c)*b-Qf(a)*d,False) for a,b in constraints if a<0 for c,d in constraints if c>0)
            add(args)
        if () in clauses:return [()],{},{}
    # Superset terms in a union can never affect visibility.
    keep=[]
    for item in sorted(set(frozenset(q) for q in clauses),key=len):
        if not any(c.issubset(item) for c in keep):keep.append(item)
    used={k for q in keep for k,_ in q}
    return keep,{k:p for k,p in polys.items() if k in used},switches

def restrict(poly,y):
    coeff={}
    y=Qf(y)
    for (i,j),c in poly.to_dict().items():coeff[i]=coeff.get(i,0)+c*y**j
    return fmpq_poly([coeff.get(i,0) for i in range(max(coeff,default=0)+1)])

def ints(p):
    if not p:return ()
    den=lcm(*(int(c.q) for c in p))
    return domain['primitive']([int(c*den) for c in p])

def fibers(shadows,height,lower,upper):
    """All positive-length visible intervals in a chart at a rational height.

    The vertical arrangement event must be excluded by the caller. A vanishing
    or exactly tangent constraint on that entire fiber needs its own trace.
    """
    polys={}
    for _,d,_ in shadows:polys.update(d)
    rows={k:restrict(p,height) for k,p in polys.items()}
    if any(not p for p in rows.values()):raise ValueError('Exceptional vertical fiber')
    cuts={lower,upper}
    for p in rows.values():
        cuts.update(r for r in domain['events'](ints(p)) if lower<r<upper)
    cuts=sorted(cuts);out=[]
    for a,b in zip(cuts,cuts[1:]):
        t=Qf(domain['separating'](a,b));cache={}
        def pos(k):
            if k not in cache:cache[k]=1 if rows[k](t)>0 else -1
            return cache[k]
        if not any(any(all(pos(k)==s for k,s in q) for q in clauses) for clauses,_,_ in shadows):
            if out and out[-1][1]==a:out[-1]=(out[-1][0],b)
            else:out.append((a,b))
    return out

def union_arrangement(law,shadows):
    """Physical two-leg domain with native occluders on a native source chart.

    Projection uses irreducible moving boundary components, their
    discriminants, leading coefficients and pair resultants. Regular slabs
    carry algebraic root functions, not fitted polygons or chart samples.
    """
    if not shadows or all(not c for c,_,_ in shadows):return None
    if any(any(not q for q in clauses) for clauses,_,_ in shadows):return [],{},dict(components=0,events=0,tests=0)
    base=law[0]
    polys={};evals={}
    def key(p):return tuple(sorted((tuple(ij),int(z.p),int(z.q)) for ij,z in p.to_dict().items()))
    def add(p):
        for factor,_ in p.factor()[1]:
            d=factor/factor.leading_coefficient();polys[key(d)]=d
    # Only the true conic limits of the single-body visible intervals are
    # needed. Spurious extensions can add events but cannot add light.
    for _,_,spans in base:
        for l,r in spans:
            for coeff,_ in (l,r):
                add(sum(c*u**i*v**j for c,(i,j) in zip(coeff,geo['powers'])))
    for clauses,guards,events in shadows:
        evals.update(guards)
        for p in events.values():add(p)
    for p in (u,u-1,u+v-1):add(p)
    stops={domain['bottom'],domain['top']}
    for a,b,_ in base:stops.update([a,b])
    def push(p):
        if not p:return set()
        dd=p.to_dict()
        if any(i for i,_ in dd):raise ArithmeticError('Uneliminated chart coordinate')
        ar=fmpq_poly([dd.get((0,j),0) for j in range(p.degrees()[1]+1)])
        es=set(domain['events'](ints(ar)));stops.update(es);return es
    active=[];splits={}
    for k,p in polys.items():
        deg=p.degrees()[0]
        if not deg:push(p);continue
        lead=sum(c*v**j for (i,j),c in p.to_dict().items() if i==deg)
        splits[k]=push(lead) | push(p.compose(0*u,v)) | push(p.compose(1+0*u,v))
        if deg>1:splits[k].update(push(p.discriminant(0)))
        for _,g in active:
            res=p.resultant(g,0)
            if not res:raise ArithmeticError('Coincident nonlinear component not collected')
            push(res)
        active.append((k,p))
    order=sorted(stops);out=[];tests=0
    for lo,hi in zip(order,order[1:]):
        y=domain['separating'](lo,hi);height=domain['rational_root'](y)
        spans=next((s for l,r,s in base if l<height<r),[])
        if not spans:continue
        low=domain['bottom'];high=domain['rational_root'](1-y)
        def base_bound(branch):
            return next(x for x,label in domain['section'](branch[0],y) if label==branch)
        base_intervals=[(base_bound(l),base_bound(r)) for l,r in spans]
        cuts={}
        for k,p in active:
            roots=sorted(set(domain['events'](ints(restrict(p,y)))))
            for i,x in enumerate(roots):
                if not(x<low or high<x):cuts[x]=(k,i)
        lines=sorted(cuts)
        if not lines or lines[0]!=low or lines[-1]!=high:raise ValueError('Missing chart edge')
        local={k:restrict(p,y) for k,p in evals.items()};inside=[]
        for a,b in zip(lines,lines[1:]):
            if not any(not(a<l or r<b) for l,r in base_intervals):continue
            t=Qf(domain['separating'](a,b));tested={}
            def positive(k):
                if k not in tested:tested[k]=1 if local[k](t)>0 else -1
                return tested[k]
            tests+=1
            if any(any(all(positive(k)==sign for k,sign in clause) for clause in terms) for terms,_,_ in shadows):continue
            if inside and inside[-1][1]==cuts[a]:inside[-1]=(inside[-1][0],cuts[b])
            else:inside.append((cuts[a],cuts[b]))
        if inside:
            if out and out[-1][1]==lo and out[-1][2]==inside and not any(lo in splits[k] for ends in inside for k,_ in ends):out[-1]=(out[-1][0],hi,inside)
            else:out.append((lo,hi,inside))
    return out,polys,dict(components=len(polys),events=len(order),tests=tests)
