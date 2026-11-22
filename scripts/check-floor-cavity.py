"""All cavity returns from an exterior floor density through the authored planar mask."""

import json
import runpy
import subprocess
from pathlib import Path

import numpy as np

freq = runpy.run_path(Path(__file__).with_name("check-cavity-frequencies.py"))


def exposed_rectangles(point):
    script = """
    import {buildRoom} from './src/room.js';
    import { shadowVolume } from './src/visibility.js';
import { projectedFootprint, partitionReceiver } from './research/lighting/aperture-partition.js';
    const room=buildRoom(), W=room.rectangles.find(s=>s.id==='north-wall');
    const eye=JSON.parse(process.argv[1]); eye[2]+=W.center[2];
    for(const b of room.roundedBoxes)
      if(b.center[2]-b.axes.reduce((a,v,i)=>a+Math.abs(v[2])*b.halfSize[i],0)<eye[2])
        throw Error('Floor input would need a curved blocker.');
    const masks=room.rectangles.filter(s=>s!==W).map(s=>projectedFootprint(W,shadowVolume(s,eye))).filter(Boolean);
    const cells=partitionReceiver(masks).filter(c=>c.lit).map(c=>c.uv.map(([u,v])=>
      [W.center[0]+u*W.axisU[0],W.center[1]+v*W.axisV[1]]));
    console.log(JSON.stringify(cells));
    """
    polys=json.loads(subprocess.check_output(["node","--input-type=module","-e",script,json.dumps(point)],text=True))
    rects=[]
    for poly in polys:
        p=np.array(poly)
        lo,hi=p.min(axis=0),p.max(axis=0)
        a=p[:,0]@np.roll(p[:,1],-1)-p[:,1]@np.roll(p[:,0],-1)
        if not np.isclose(a/2,np.prod(hi-lo),rtol=1e-12,atol=1e-14):
            raise ValueError("the endpoint Fourier contraction needs a rectangular aperture")
        rects.append([lo[0],hi[0],lo[1],hi[1]])
    return rects


def sinc_derivative(t):
    tiny=abs(t)<0.002
    value=np.divide(np.cos(t)-freq['sinc'](t),t,out=np.zeros_like(t),where=~tiny)
    x=t[tiny]
    value[tiny]=x*(-1/3+x*x*(1/30-x*x/840))
    return value


def floor_source(paper,wall,point):
    rects=exposed_rectangles(point)
    pc,_=freq['face'](paper)
    xp,yp,h=point
    def transform(boundary,periods,wide):
        n=np.ceil(35*periods/(2*np.pi*h)).astype(int)
        k=freq['frequencies'](periods,n)
        extent=[max(abs(r-z) for r in wall[i*2:i*2+2]) for i,z in enumerate(point[:2])]
        if boundary=='dirichlet':
            assert np.all(np.array(extent)<=periods/2)
            k=[f[:-1]+np.pi/L for f,L in zip(k,periods)]
        phase=[np.exp(-1j*f*(z-c)) for f,z,c in zip(k,point[:2],pc)]
        A=freq['multiplier'](k,h)*(phase[0][:,None]*phase[1])/(periods.prod()*h)
        total=np.zeros(tuple(map(len,wide)),complex)
        for rect in rects:
            c,a=freq['face'](rect)
            test=[]
            for i,(kw,kf) in enumerate(zip(wide,k)):
                delta=kf-kw[:,None]
                t=delta*a[i]
                sinc=freq['sinc'](t)
                if i==1:
                    sinc=(c[i]-yp)*sinc-1j*a[i]*sinc_derivative(t)
                test.append(2*a[i]/periods[i]*np.exp(1j*delta*(c[i]-pc[i]))*sinc)
            total+=(test[0]@A)@test[1].T
        ymax=wall[3]-yp
        error=ymax/(h*periods.prod())*freq['tail_l2'](h,periods,n-(boundary=='dirichlet'),0.5)**2
        # The floor source is a point density. Its free wall maximum is at y=h/sqrt(3).
        source_max=9/(16*np.sqrt(3)*np.pi*h*h)
        image=freq['image_density'](wall,(xp,xp,yp,yp),periods,h,1)
        return total,source_max+ymax/h*image,error,dict(source_point=point,visible_rectangles=rects,
                                                        floor_orders=n.tolist())
    return transform


def main():
    p,w,h,rp,rw,_,_=freq['cavity']['room']()
    paper,wall=map(freq['cavity']['bbox'],(p,w))
    root=Path(__file__).resolve().parents[1]
    pair=json.loads((root/'benchmarks/tilted-wall-kernel.json').read_text())['physical']
    results=[]
    for case in pair:
        point=case['floor_point']
        assert point[2]>h # This floor position cannot illuminate the back of the paper directly.
        probe=case['paper_point'][:2]
        _,report=freq['physical_check'](paper,wall,h,[point[0],point[1],point[2]],rp,rw,[1.,1.,1.],
                        [probe],[(7.2,3.6)],floor_source(paper,wall,point))
        bounds={}
        initial=[]
        red=rp[0]*rw[0]
        for r in report['solves']:
            sign=-1 if r['boundary']=='dirichlet' else 1
            c=r['cases'][0]['channels']
            bounds['lower' if sign<0 else 'upper']=[v['values'][0]+sign*v['allowance'] for v in c]
            initial.append(r['first_effective_red'][0]+sign*red*(r['lamp_transform']['uniform_series_error']+5e-10))
        exact=case['visible_kernel']*red
        assert initial[1]<=exact<=initial[0],(initial,exact)
        assert np.all(np.array(bounds['lower'])<=bounds['upper'])
        results.append(dict(paper_probe=probe,floor_point=point,wall_eliminated_first_red=exact,
                            first_red_interval=sorted(initial),settled_density=bounds,details=report))
    print(json.dumps(results,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
