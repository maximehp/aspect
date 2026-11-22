"""Check the fixed-lamp source for the scalar dilation construction.

Run with NumPy, SciPy, mpmath and python-flint. The native geometry and conic
arrangement use existing research entry points. Area quadrature is verification.
"""
from fractions import Fraction
from pathlib import Path
import json
import runpy
import subprocess

import mpmath as mp
import numpy as np
from flint import ctx
from numpy.polynomial import Polynomial
from scipy.integrate import quad_vec

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CONIC = runpy.run_path(HERE / "conic-lamp.py")
DOMAIN = CONIC["domain"]
LAMP_X, LAMP_Y, HEIGHT = -5.5, 3.95, 5.6
RED = .82*30*HEIGHT
POWERS = ((0,0),(1,0),(0,1),(2,0),(1,1),(0,2),(4,2))


def native_aperture(lamp_y_shift=0, *, angle_degrees=24, planar_only=False):
    js = """
    import {buildRoom} from './src/room.js';
    import {sceneGeometry} from './src/cpu-geometry.js';
    import {compileIncidence} from './src/optical-incidence.js';
    import {lampAreaDomains} from './research/lighting/lamp-area.js';
    import {sceneHash} from './scripts/studio-response-file.mjs';
    const room=buildRoom({slats:1,angle:Number(process.argv[2])*Math.PI/180});
    room.lightPosition=[...room.lightPosition];
    room.lightPosition[1]+=Number(process.argv[1]);
    const pose=sceneGeometry(room);
    const shapes=process.argv[3]==="planar"? pose.shapes.filter(s=>room.rectangles.some(r=>r.id===s.id)):pose.shapes;
    const g=compileIncidence(shapes);
    const p=shapes.findIndex(v=>v.id==='print-paper');
    const w=shapes.findIndex(v=>v.id==='north-wall');
    const row=lampAreaDomains(g,pose.lightPosition)(shapes[p].center,[0,0,-1],p)[w];
    const solids=g.map(v=>v.solid?{rows:v.solid.rows,core:v.solid.core,radius:v.solid.radius}:null);
    console.log(JSON.stringify({signature:sceneHash(room),row,solids},(_,v)=>typeof v==='bigint'?v.toString():v));
    """
    return json.loads(subprocess.check_output(["node","--input-type=module","-e",js,"--",str(float(lamp_y_shift)),str(float(angle_degrees)),"planar" if planar_only else "all"],cwd=ROOT))


def branches(data):
    row = data["row"]
    for cell in [dict(poly=p,cuts=[]) for p in row["cells"]] + row["curvedCells"]:
        poly = cell["poly"]
        for i in range(1,len(poly)-1):
            tri = [poly[0],poly[i],poly[i+1]]
            legs = [DOMAIN["make_leg"](data["solids"][c["owner"]],c["eye"],tri)
                    for c in cell["cuts"]]
            bands, _ = DOMAIN["aperture"](legs)
            coords = [[Fraction(int(a), int(vertex[3])) for a in vertex[:3]] for vertex in tri]
            yield coords, bands


def boundary_moments(arcs):
    # Collect all boundary differentials in one pass for each independent input.
    max_x = max(a for a,b in POWERS)
    max_y = max(b for a,b in POWERS)
    powers = [(a,b) for a in range(max_x+1) for b in range(max_y+1)]
    px = np.array([a for a,b in powers])
    py = np.array([b for a,b in powers])
    totals = np.zeros(1+3*len(powers))
    quartic = None
    for X,Y,W,line,sign in arcs:
        x,y,w = [Polynomial([float(v) for v in p.coeffs()] or [0.]) for p in (X,Y,W)]
        u,v = x-LAMP_X*w, y-LAMP_Y*w
        dx,dy = x.deriv()*w-x*w.deriv(), y.deriv()*w-y*w.deriv()
        if not line and quartic is None:
            candidate = (HEIGHT*w)**2+u*u+v*v
            if len(candidate.coef)==5:
                quartic = candidate
        def integrand(t):
            den = w(t)
            a,b = u(t)/den, v(t)/den
            nx,ny = dy(t)/den**2, -dx(t)/den**2
            r = np.sqrt(HEIGHT**2+a*a+b*b)
            flux = a*nx+b*ny
            mono = (a**px)*(b**py)/r
            return sign*np.r_[flux/(HEIGHT*r*(r+HEIGHT)), mono*nx, mono*ny, mono*flux]
        totals += quad_vec(integrand,-1.,1.,epsabs=1e-12,epsrel=2e-13)[0]
    xedge,yedge,radial = [dict(zip(powers,v)) for v in np.split(totals[1:],3)]
    mass = {(0,0):totals[0]}
    for a,b in sorted(powers,key=sum):
        if a+b == 0:
            continue
        is_x = a>0
        k = a if is_x else b
        first = (a-1,b) if is_x else (a,b-1)
        val = -(xedge if is_x else yedge)[first]
        if k>1:
            prev = (a-2,b) if is_x else (a,b-2)
            val += (k-1)*(radial[prev]-HEIGHT**2*mass[prev])/(sum(prev)+1)
        mass[a,b] = val
    return np.array([mass[key] for key in POWERS]), quartic


def check_master(S):
    # A polynomial and a third-order pole, using the same native quartic.
    j, pole = 6, 2.
    d = S.deriv()
    def master(t):
        return 1/np.sqrt(S(t))
    def original(t):
        return np.array([t**(j+3),1/(t-pole)**3])*master(t)
    # The two exact derivative primitives remove the highest power/pole.
    leading = (j+2)*S.coef[-1]
    P = Polynomial([0.,1.])
    reduced = P**(j+3)-(j*(P**(j-1))*S+.5*(P**j)*d)/leading
    def remainder(t):
        a = t-pole
        # d(sqrt(S)/(t-pole)^2) * sqrt(S) = S'/(2a^2)-2S/a^3
        # S(t)-S(pole) contains a factor of a, so this has pole order <=2.
        lower_pole = -(S(t)-S(pole))/(S(pole)*a**3) + d(t)/(4*S(pole)*a*a)
        return np.array([reduced(t),lower_pole])*master(t)
    def primitive(t):
        return np.sqrt(S(t))*np.array([t**j/leading,-1/(2*S(pole)*(t-pole)**2)])
    target = quad_vec(original,-1.,1.,epsabs=1e-13)[0]
    rec = primitive(1.)-primitive(-1.)+quad_vec(remainder,-1.,1.,epsabs=1e-13)[0]
    return float(np.max(abs(rec-target))/max(np.max(abs(target)),1e-12))


def area_reference(tri,bands):
    # Integrate the original lamp density in two coordinates on the same exact cut.
    pts = np.array(tri,float)[:,:2]
    u,v = pts[1]-pts[0],pts[2]-pts[0]
    jac = abs(u[0]*v[1]-u[1]*v[0])
    out = np.zeros(len(POWERS)+1)
    a = np.array([k for k,j in POWERS])
    b = np.array([j for k,j in POWERS])
    z, weight = np.polynomial.legendre.leggauss(52)
    for low,high,spans in bands:
        if not spans:
            continue
        l,r = [float(DOMAIN["root_value"](q)) for q in (low,high)]
        for left,right in spans:
            def line(t):
                i,j = [float(DOMAIN["branch_value"](s,mp.mpf(t))) for s in (left,right)]
                p = (i+j)/2+(j-i)*z/2
                points = pts[0]+p[:,None]*u+t*v
                x,y = (points-np.array([LAMP_X,LAMP_Y])).T
                density = (HEIGHT*HEIGHT+x*x+y*y)**(-1.5)
                tests = (x[:,None]**a)*(y[:,None]**b)
                distance = np.sum((points-[.25,1.94])**2,axis=1)
                kernel = .92*.04**2/(np.pi*(.04**2+distance)**2)
                return jac*(j-i)/2*(weight*density)@np.column_stack((tests,kernel))
            out += quad_vec(line,l,r,epsabs=2e-13,epsrel=2e-11)[0]
    return out


if __name__=="__main__":
    mp.mp.dps = 65
    data = native_aperture()
    arcs = []
    values = np.zeros(len(POWERS)+1)
    triangles = 0
    with ctx.workprec(320):
        for tri,bands in branches(data):
            arcs.extend(CONIC["edges"](tri,2,bands))
            values += area_reference(tri,bands)
            triangles += 1
    moments, S = boundary_moments(arcs)
    relative = max(abs(moments-values[:-1])/np.maximum(abs(values[:-1]),1e-16))
    quartic_error = check_master(S)
    print("scene",data["signature"],"triangles",triangles,"arcs",len(arcs),
          "curved",sum(not a[3] for a in arcs))
    print("red lamp-relative area moments by exponent",list(zip(POWERS,map(float,RED*moments))))
    print("normalized wall mean",RED*moments[0]/(6.8*3.7),
          "relative difference",relative,"native quartic reduction",quartic_error)
    print("center direct red, independent area",RED*values[-1])
    assert relative < 1.e-10 and quartic_error<1.e-8
