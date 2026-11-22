"""A moving rounded-slat shadow on the eliminated intermediate wall."""

import json
import runpy
import subprocess
from pathlib import Path
from time import perf_counter

import mpmath as mp
import numpy as np
from numpy.polynomial import Polynomial as Poly
from scipy.integrate import quad_vec

tilt=runpy.run_path(Path(__file__).with_name("check-tilted-wall.py"))

NODE="""
import {buildRoom} from './src/room.js';
import { shadowVolume } from './src/visibility.js';
import { partitionReceiver, projectedFootprint } from './research/lighting/aperture-partition.js';
import {filletFootprint} from './src/fillet-footprint.js';
import {hitRoundedBox} from './src/rounded-intersection.js';
const {p,q,angle,checks}=JSON.parse(await new Promise(resolve=>{
  let s='';process.stdin.on('data',d=>s+=d);process.stdin.on('end',()=>resolve(s));
}));
const scene=buildRoom({slats:1,angle:angle*Math.PI/180});
const wall=scene.rectangles.find(s=>s.id==='north-wall');
const eyes=[p,q].map(v=>[v[0],v[1],v[2]+wall.center[2]]);
const box=scene.roundedBoxes[0];
if(checks) {
  console.log(JSON.stringify(checks.map(([x,y])=>{
    const eye=eyes[1],point=[x,y,wall.center[2]],d=point.map((v,i)=>v-eye[i]);
    return !!hitRoundedBox(box,eye,d,1e-10,1-1e-10);
  })));
} else {
  const masks=eyes.flatMap(eye=>scene.rectangles.filter(s=>s!==wall)
    .map(s=>projectedFootprint(wall,shadowVolume(s,eye))).filter(Boolean));
  const lit=partitionReceiver(masks).filter(s=>s.lit).map(s=>s.uv.map(([u,v])=>
    [wall.center[0]+wall.axisU[0]*u,wall.center[1]+wall.axisV[1]*v]));
  const chart={c:wall.center,n:[0,0,1],ax:[1,0,0],v:[0,1,0]};
  const low=box.center[2]-box.axes.reduce((v,a,i)=>v+Math.abs(a[2])*box.halfSize[i],0);
  if(low <= eyes[0][2])throw Error('First leg also needs the solid silhouette.');
  const outline=filletFootprint(chart,box,eyes[1]);
  if(!outline) throw Error('Slat projection unavailable.');
  console.log(JSON.stringify({lit,outline,center:wall.center.slice(0,2)}));
}
"""


def shape_case(p,q,angle,checks=None):
    req=dict(p=p,q=q,angle=angle)
    if checks is not None:
        req['checks']=checks
    return json.loads(subprocess.check_output(['node','--input-type=module','-e',NODE],
                                              input=json.dumps(req),text=True))


def line(a,b):
    return Poly([a,b-a]),Poly([1.])


def at(curve,t):
    z,h=curve
    return z(t)/h(t)


def restricted(curve,a,b):
    u=Poly([a,b-a])
    return tuple(p(u) for p in curve)


def roots(c):
    return [float(np.real(t)) for t in c.trim().roots() if abs(t.imag)<1e-9 and 0<t.real<1]


def arcs(program,center):
    count=int(program[0])
    bands=np.asarray(program[1:1+4*count]).reshape(-1,4)
    fns=np.asarray(program[1+4*count:]).reshape(-1,5)
    def coord(index,y):
        x,y0,m,a,b=fns[int(index)]
        return center[0]+x+m*(y-y0)+a*np.sqrt(max(0.,1-((y-y0)/b)**2))
    def interval(y):
        y-=center[1]
        for a,b,l,r in bands:
            if a<=y<=b:
                return coord(l,y),coord(r,y)
        return None
    outline=[]
    for side in (2,3):
        runs=[]
        for row in bands:
            lo,hi,idx=row[0],row[1],int(row[side])
            if runs and idx==runs[-1][2]:
                runs[-1][1]=hi
            else:
                runs.append([lo,hi,idx])
        for lo,hi,idx in runs:
            if side==2:
                lo,hi=hi,lo
            x,y0,m,a,b=fns[idx]
            if a==0:
                outline.append(line(complex(coord(idx,lo),center[1]+lo),complex(coord(idx,hi),center[1]+hi)))
                continue
            start,end=np.arcsin(np.clip((np.array([lo,hi])-y0)/b,-1,1))
            mid=(start+end)/2
            radius=a*np.cos(mid)+(m+1j)*b*np.sin(mid)
            tangent=-a*np.sin(mid)+(m+1j)*b*np.cos(mid)
            T=Poly([-1.,2.])*np.tan((end-start)/4)
            H=1+T*T
            Z=complex(center[0]+x,center[1]+y0)*H+radius*(1-T*T)+2*tangent*T
            outline.append((Z,H))
    for row,end in ((bands[0],0),(bands[-1],1)):
        y=row[end]
        a,b=(coord(j,y)+1j*(y+center[1]) for j in row[2:])
        if abs(b-a)>1e-8:
            outline.append(line(a,b) if end==0 else line(b,a))
    return outline,interval


def exposed_boundary(polys,outline,interval):
    kept=[]
    for poly in polys:
        edge_cuts=[[0.,1.] for _ in poly]
        for curve in outline:
            z,h=curve
            cuts=[0.,1.]
            for i,(a,b) in enumerate(zip(poly,poly[1:]+poly[:1])):
                v=b-a
                if abs(v)<1e-13:
                    continue
                eq=(z-h*a)*v.conjugate()
                for t in roots(Poly(eq.coef.imag)):
                    e=((at(curve,t)-a)/v).real
                    if -1e-10<e<1+1e-10:
                        cuts.append(t)
                        edge_cuts[i].append(np.clip(e,0.,1.))
            knots=sorted(cuts)
            for a,b in zip(knots,knots[1:]):
                if b-a<1e-11:
                    continue
                pt=at(curve,(a+b)/2)
                if all(((q-p).conjugate()*(pt-p)).imag>=-1e-11
                       for p,q in zip(poly,poly[1:]+poly[:1])):
                    kept.append(restricted(curve,b,a))
        for (a,b),cuts in zip(zip(poly,poly[1:]+poly[:1]),edge_cuts):
            knots=sorted(cuts)
            for t,u in zip(knots,knots[1:]):
                if (u-t)*abs(b-a)<1e-11:
                    continue
                pt=a+(b-a)*(u+t)/2
                span=interval(pt.imag)
                if span is None or not span[0]<=pt.real<=span[1]:
                    kept.append(line(a+t*(b-a),a+u*(b-a)))
    return kept


def section(poly,y):
    xs=[a.real+(b.real-a.real)*(y-a.imag)/(b.imag-a.imag)
        for a,b in zip(poly,poly[1:]+poly[:1]) if min(a.imag,b.imag)<y<max(a.imag,b.imag)]
    return (min(xs),max(xs)) if xs else None


def check(p,q,angle):
    data=shape_case(p,q,angle)
    outline,interval=arcs(data['outline'],data['center'])
    polys=[[complex(*v) for v in poly] for poly in data['lit']]
    curves=exposed_boundary(polys,outline,interval)
    nonlinear=sum(h.degree()>0 for z,h in curves)
    n1,n2=(0,0,-1),(1,0,0)
    start=perf_counter()
    with mp.workdps(48):
        value=float(tilt['_wall_kernel'](p,q,n1,n2,[],arcs=[(z.coef,h.coef) for z,h in curves]))
    elapsed=perf_counter()-start
    # Numerical reference in original physical wall coordinates.
    def row(y):
        cut=interval(y)
        def point(x):
            result=1.
            for f,n in ((p,n1),(q,n2)):
                dx,dy,h=x-f[0],y-f[1],f[2]
                result*=h*max(0.,dx*n[0]+dy*n[1]-h*n[2])/(np.pi*(h*h+dx*dx+dy*dy)**2)
            return result
        out=0.
        for poly in polys:
            span=section(poly,y)
            if span is None:
                continue
            lo,hi=span
            pieces=[span] if cut is None else [(lo,min(hi,cut[0])),(max(lo,cut[1]),hi)]
            for a,b in pieces:
                if b>a:
                    out+=quad_vec(point,a,b,epsabs=2e-14)[0]
        return out
    knots=[pt.imag for poly in polys for pt in poly]
    knots += [at(c,t).imag for c in curves+outline for t in (0.,1.)]
    ref=quad_vec(row,0.,3.7,points=[v for v in knots if 0<v<3.7],epsabs=3e-13,epsrel=2e-9)[0]
    assert abs(value-ref)<max(1e-12,2e-7*ref),(value,ref)
    # Deliberately query the narrow neighbourhood on each side of every curved silhouette.
    pts=[]
    for curve in outline:
        z=at(curve,0.43)
        pts.extend([[z.real+eps,z.imag] for eps in (-1e-5,1e-5)])
    oracle=shape_case(p,q,angle,pts)
    pred=[(s:=interval(y)) is not None and s[0]<=x<=s[1] for x,y in pts]
    assert np.all(np.array(oracle)==pred)
    return dict(angle=angle,paper=p,exterior_wall=q,curved_arcs=nonlinear,straight_terms=len(curves)-nonlinear,
                integral=value,independent_area=float(ref),near_limb_intersections=len(pts),
                endpoint_seconds=elapsed)


def main():
    results=[check((.25,1.94,.04),(-6.9,3.7,6.4),a) for a in (24,-46)]
    assert any(v['curved_arcs']>0 for v in results)
    print(json.dumps(results,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
