"""Check finite pole/log sums on the actual studio's rounded shadow contours."""
import json
import math
from pathlib import Path
import runpy
import subprocess
from scipy.integrate import quad
import numpy as np

primitive=runpy.run_path(Path(__file__).resolve().parents[1]/'research/lighting/conic-primitive.py')
coefficients,compile_primitive,evaluate=(primitive[k] for k in ('coefficients','compile_primitive','evaluate'))
sp,t=primitive['sp'],primitive['t']
records=json.loads(subprocess.check_output(['node','scripts/studio-conic-arcs.mjs']))
# Exercise Hermite's repeated-pole part independently, including a polynomial.
for f,g,expected in [(1,(1+t*t)**2,.5+math.pi/4),(t*t,1,2/3),(1,4-t*t,math.log(3)/2)]:
    actual=evaluate(compile_primitive(sp.Poly(f,t,domain=sp.QQ),sp.Poly(g,t,domain=sp.QQ)))
    assert abs(actual-expected)<1e-14
rows=[]
for scene in records:
    targets=[]
    for face in scene['targets']:
        arcs=face['arcs']
        if not arcs:
            targets.append({'id':face['id'],'arcs':None if arcs is None else 0,
                            'unavailableProjections':face['unavailable']})
            continue
        # A regular independent position, including the hidden paper side and
        # the certified floor jump. No horizon clipping is assumed; this tests
        # the signed vector-area component of the aperture before weighting.
        p=[.25,1.94,-4.36] if face['id']!='print-paper' else [-1.8809564113417876,0.,-2.914904366654522]
        n=[.08,-.2,1.]
        result=oracle=0.; worst=0.;degree=0
        for arc in arcs:
            f,g=coefficients(arc,face,p,n)
            part=compile_primitive(f,g)
            result_i=evaluate(part)
            D=np.array(arc,dtype=float)
            M=np.array([face['U'],face['V'],np.asarray(face['center'])-p]).T@D
            def numerical(s):
                v=M@np.array([1.,s,s*s]);dv=M[:,1]+2*s*M[:,2]
                return np.dot(n,np.cross(v,dv))/np.dot(v,v)
            ref=quad(numerical,-1.,1.,epsabs=1e-12)[0]
            worst=max(worst,abs(result_i-ref));degree=max(degree,g.degree())
            result+=result_i;oracle+=ref
        assert worst<2e-11,(scene['name'],face['id'],worst)
        targets.append({'id':face['id'],'arcs':len(arcs),'unavailableProjections':face['unavailable'],
                        'denominatorDegree':degree,'signedMoment':result/(2*math.pi),
                        'quadrature':oracle/(2*math.pi),'maxArcDifference':worst})
    rows.append({'scene':scene['name'],'targets':targets})
print(json.dumps({'scope':'Signed cosine component on the supplied native contour coefficients',
                  'scenes':rows},indent=2))
