"""Meridian Foundry. Compile moving turned solids and affine domains into one World packet."""
import argparse,json,time
from pathlib import Path
import numpy as np
import meridian as m
from radial import profile,curve,cylinder,revolve

X,Y,Z=m.X,m.Y,m.Z

def assemblies():
    base=profile([(.01,.53),(.13,.53),(.2,.46),(.38,.39),(.56,.31),
                  (2.85,.31),(3.06,.45),(3.34,.45),(3.46,.34)])
    groove=curve(lambda z:.44+.045*np.cos((z-.02)*44),.02,.25,88,.0004)
    pedestal=('cut',('union',base,groove),cylinder(-.01,3.6,.21))
    collar=profile([(-.11,.33),(-.08,.44),(-.025,.45),(0,.40),(.025,.45),(.08,.44),(.11,.33)])
    collar=('cut',collar,cylinder(-.15,.15,.30))
    for z in [6.8,3.2,-.4,-4,-7.6,-11.2]:
        for side in [-1,1]:
            p=side*4.78*X+z*Z
            yield pedestal,p,X,-Z,1,0
            for y in [.44,2.86]:
                yield collar,p+y*Y,X,-Z,3,0
    # A convex meridian truncated by a planar end. A coaxial through-drill
    # and a deeper counterbore leave luminous material visible at the centre.
    c=2.66*Y
    rim=curve(lambda z:.238-4.6*(z-.045)**2,-.03,.15,9.2,.0002)
    rim=('meet',rim,cylinder(-.05,.16,.23))
    rim=('cut',rim,('union',cylinder(-.05,.18,.145),cylinder(.123,.18,.19)))
    dome=curve(lambda z:.143*(1-(z/.145)**2),0,.145,14,.00012)
    for i in range(6):
        yield rim,c+.803*Z,X,Y,3,6+i
        yield dome,c+.804*Z,X,Y,7 if i%2 else 6,6+i
    # Turn the central hub and surround the transit with stepped copper.
    hub=('cut',profile([(-.095,.82),(-.04,.85),(.04,.84),(.073,.77),(.083,.64)]),
         cylinder(-.1,.1,.58))
    yield hub,c+.338*Z,X,Y,4,5
    bead=curve(lambda z:.036*(1-(z/.062)**2),-.062,.062,19,.0003)
    for i in range(40):
        t=i*m.tau/40
        yield bead,c+.44*Z+.69*(np.cos(t)*X+np.sin(t)*Y),X,Y,5 if i%4 else 6,5

# Same solids in the primary comparison. The fine-all control separately
# increases their angular precision. Input profile interpolation is fixed.
CASES={
    'sector':(0,False,False,.00035),
    'native':(0,False,True,.00035),
    'split':(0,True,True,.00035),
    'splitManual':(0,True,False,.00035),
    'adaptive':(-100,False,False,.00035),
    'fine':(-10,False,False,.00035),
    'refined':(-100,False,False,.00005)
}

def make(d,name,assets,solids=assemblies):
    d.mkdir()
    for f in assets.glob('*.png'):
        (d/f.name).write_bytes(f.read_bytes())
    frames=[m.pose(i) for i in range(240)]
    (d/'frames.json').write_text(json.dumps(frames))
    n,split,native,tol=CASES[name]
    start=time.perf_counter()
    s=m.observatory()
    if n:s=m.mesh(s,n,d)
    else:
        for b in s['ellipses']:
            if split:b['interiorSides']=32
    s['firstLandings']=native
    draws=s.setdefault('draws',[])
    prototypes={}
    tris=0
    with (d/'vertices.bin').open('ab') as v,(d/'indices.bin').open('ab') as ix:
        for tree,p,u,w,mat,g in solids():
            key=repr(tree),tuple(u),tuple(w)
            if key not in prototypes:prototypes[key]=revolve(tree,np.zeros(3),u,w,tol)
            a,b=prototypes[key]
            out=a.copy()
            out[:,:3]+=p
            draws.append(dict(first=ix.tell()//4,count=b.size,material=mat,object=g))
            (b+v.tell()//32).astype('<u4').tofile(ix)
            out.tofile(v)
            tris+=len(b)
    (d/'scene.json').write_text(json.dumps(s))
    print('construct',name,'ms',round(1000*(time.perf_counter()-start),3),'prototypes',len(prototypes),'solid triangles',tris,
          'packet bytes',sum((d/k).stat().st_size for k in ('scene.json','vertices.bin','indices.bin')),flush=True)

if __name__=='__main__':
    import tempfile
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('destination',type=Path)
    p.add_argument('--mode',choices=CASES,default='split')
    a=p.parse_args()
    with tempfile.TemporaryDirectory() as q:
        m.finishes(Path(q))
        make(a.destination,a.mode,Path(q))
