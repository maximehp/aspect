"""Eliminate a finite planar reflector between two free, independently oriented points.

The analytic calculation integrates rational edge functions and endpoint dilogarithms.
Only the independent verifier performs area quadrature.
"""

import json
import runpy
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec

primitive=runpy.run_path(Path(__file__).resolve().parents[1]/"research/lighting/two-pole-aperture.py")
wall_kernel=primitive["wall_kernel"]
_wall_kernel=primitive["_wall_kernel"]
clip=primitive["clip"]

def area(first,second,n1,n2,polygon):
    # Independent area oracle and hemisphere test in the original wall coordinates.
    p=np.asarray(polygon)
    centre=np.mean(p)
    def integrand(z):
        out=np.ones_like(z.real)
        for f,n in ((first,n1),(second,n2)):
            dx,dy,h=z.real-f[0],z.imag-f[1],f[2]
            out*=h*np.maximum(0,n[0]*dx+n[1]*dy-n[2]*h)/(np.pi*(dx*dx+dy*dy+h*h)**2)
        return out
    # Adaptive polar rays from a triangle vertex are for verification only.
    total=0.
    for a,b in zip(p,np.roll(p,-1)):
        jac=np.imag(np.conj(a-centre)*(b-centre))
        def fan(t):
            v=a+t*(b-a)-centre
            cuts=[]
            for f,n in ((first,n1),(second,n2)):
                offset=n[0]*(centre.real-f[0])+n[1]*(centre.imag-f[1])-n[2]*f[2]
                slope=n[0]*v.real+n[1]*v.imag
                if slope and 0<-offset/slope<1:
                    cuts.append(-offset/slope)
            return quad_vec(lambda s:s*integrand(centre+s*v),0,1,epsabs=2e-14,
                            epsrel=2e-12,points=cuts)[0]
        total+=jac*quad_vec(fan,0,1,epsabs=2e-14,epsrel=2e-12)[0]
    return float(total)


def unit(v):
    return tuple(np.asarray(v)/np.linalg.norm(v))


def room_transfer_checks():
    import subprocess
    from time import perf_counter
    script = """
      import {buildRoom} from './src/room.js';
      import { shadowVolume } from './src/visibility.js';
import { projectedFootprint, partitionReceiver } from './research/lighting/aperture-partition.js';
      const scene=buildRoom(), wall=scene.rectangles.find(o=>o.id==='north-wall');
      const [p,q]=JSON.parse(process.argv[1]), z=wall.center[2];
      const eyes=[p,q].map(v=>[v[0],v[1],v[2]+z]);
      for(const box of scene.roundedBoxes) {
        const reach=box.axes.reduce((a,b,i)=>a+Math.abs(b[2])*box.halfSize[i],0);
        if(box.center[2]-reach<Math.max(...eyes.map(e=>e[2])) && box.center[2]+reach>z)
          throw Error('This fixture needs a curved visibility aperture.');
      }
      const masks=eyes.flatMap(eye=>scene.rectangles.filter(o=>o!==wall)
        .map(o=>projectedFootprint(wall,shadowVolume(o,eye))).filter(Boolean));
      const polygons=partitionReceiver(masks).filter(o=>o.lit).map(o=>o.uv.map(([u,v])=>
        [wall.center[0]+wall.axisU[0]*u,wall.center[1]+wall.axisV[1]*v]));
      console.log(JSON.stringify({polygons,sheets:scene.rectangles,wall}));
    """
    results=[]
    for p,q in [((.25,1.94,.04),(.4,0,.20)),((1.10,1.95,.04),(-.53,0,.43))]:
        raw=json.loads(subprocess.check_output(["node","--input-type=module","-e",script,json.dumps([p,q])],text=True))
        wall=raw["wall"]
        polys=[[complex(*v) for v in poly] for poly in raw["polygons"]]
        # Independently intersect both open segments with each actual sheet.
        rng=np.random.default_rng(731)
        u,v=rng.uniform(-1,1,(2,4096))
        wall_pts=np.array(wall["center"])+u[:,None]*wall["axisU"]+v[:,None]*wall["axisV"]
        visible=np.ones(len(u),dtype=bool)
        for eye in (p,q):
            pos=np.array(eye)+[0,0,wall["center"][2]]
            direction=wall_pts-pos
            for sheet in raw["sheets"]:
                centre,U,V=map(np.asarray,[sheet["center"],sheet["axisU"],sheet["axisV"]])
                normal=np.cross(U,V)
                den=direction@normal
                t=np.divide((centre-pos)@normal,den,out=np.zeros(len(u)),where=den!=0)
                at=pos+t[:,None]*direction-centre
                visible &= ~((t>1e-11)&(t<1-1e-11)&(abs(at@U)<=(U@U))&(abs(at@V)<=(V@V)))
        z=wall_pts[:,0]+1j*wall_pts[:,1]
        union=np.zeros(len(z),dtype=bool)
        for poly in polys:
            union|=np.logical_and.reduce([np.imag(np.conj(b-a)*(z-a))>=-1e-13
                                          for a,b in zip(poly,poly[1:]+poly[:1]) if a!=b])
        assert np.all(union==visible)
        n1,n2=(0.,0.,-1.),(0.,1.,0.)
        start=perf_counter()
        value=float(sum(wall_kernel(p,q,n1,n2,poly) for poly in polys))
        seconds=perf_counter()-start
        reference=sum(area(p,q,n1,n2,poly) for poly in polys)
        assert abs(value/reference-1)<2e-10
        A,B=np.array(wall["axisU"])[0],np.array(wall["axisV"])[1]
        cx,cy,_=wall["center"]
        full=[complex(cx+i*A,cy+j*B) for i,j in [(-1,-1),(1,-1),(1,1),(-1,1)]]
        clear=float(wall_kernel(p,q,n1,n2,full))
        assert 0<value<clear
        results.append(dict(paper_point=p,floor_point=q,visible_polygons=len(polys),
                           physical_edges=sum(map(len,polys)),clear_kernel=clear,
                           visible_kernel=value,area_check=reference,endpoint_seconds=seconds,
                           segment_visibility_checks=len(u),visibility_mismatches=0))
    return results


def main():
    poly=[complex(-1,-.8),complex(1.2,-.65),complex(.98,.94),complex(-.9,1.06)]
    down=(0.,0.,-1.)
    cases=[
        ("tilted normals, unequal heights",(.13,-.08,.33),(.47,.24,.58),unit((-.2,.4,-1)),unit((.3,.2,-1)),poly),
        ("independent horizons",(.13,-.08,.33),(.47,.24,.58),unit((1,.2,-.2)),unit((-.1,1,-.2)),poly),
        ("coaxial projections",(.13,-.08,.33),(.13,-.08,.58),unit((-.2,.3,-1)),unit((.3,.2,-1)),poly),
        ("coincident points",(.13,-.08,.33),(.13,-.08,.33),unit((-.2,.3,-1)),unit((.3,.2,-1)),poly),
        ("nearly coaxial",(.13,-.08,.33),(.130000001,-.08,.58),down,down,poly),
        ("limiting points on wall edge",(-.375,0,.5),(.375,0,.5),down,down,
         [-1+0j,1+0j,1+1j,-1+1j]),
        ("empty hemisphere",(0.,0.,.4),(.3,.2,.6),(0.,0.,1.),down,poly),
    ]
    results=[]
    for label,p,q,a,b,wall in cases:
        v=float(wall_kernel(p,q,a,b,wall))
        reverse=float(wall_kernel(q,p,b,a,wall))
        ref=area(p,q,a,b,wall)
        assert abs(v-ref)<2e-9*max(1.,abs(ref)),(label,v,ref)
        assert abs(v-reverse)<2e-11*max(1.,abs(v)),(label,v,reverse)
        results.append(dict(case=label,first=p,second=q,normals=[a,b],kernel=v,area=ref,reverse=reverse))
    room_data=room_transfer_checks()
    print(json.dumps(dict(generic=results,physical=room_data),indent=2,allow_nan=False))


if __name__=='__main__':
    main()
