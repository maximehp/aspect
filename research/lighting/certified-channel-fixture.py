"""Numerical checks of the finite residual/readout identity on the real cavity.
uv run --with scipy --with numpy research/lighting/certified-channel-fixture.py FROZEN_NPZ
Only the independent finite-equation check below uses the frozen matrix.
"""
import ast
import itertools
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss

def triang(a,b,c):
    return 2*np.arctan2(a@np.cross(b,c),1+a@b+b@c+c@a)
def unit(v):
    return v/np.linalg.norm(v,axis=-1,keepdims=True)
def native_lamp():
    # Reuse the existing independent geometry exporter without running its R21 solve.
    tree=ast.parse(Path(__file__).with_name("cavity-native-fourier.py").read_text())
    js=next(ast.literal_eval(v.value) for v in tree.body if isinstance(v,ast.Assign)
            and any(isinstance(k,ast.Name) and k.id=="JS" for k in v.targets))
    js=js.replace('JSON.stringify({rows,','JSON.stringify({box:room.roundedBoxes[0],rows,')
    data=json.loads(subprocess.check_output(["node","--input-type=module","-e",js,"--","24"]))
    box=data['box'];lamp=np.array(data['lamp']);center=np.array(data['center'])
    su,sv=np.array(data['axes'])
    radii=np.array(box['halfSize'])-box['radius']
    cores=np.array([box['center']+(np.array(sign)*radii)@np.array(box['axes'])-lamp
                    for sign in itertools.product((-1,1),repeat=3)])
    axes=unit(cores)
    cosines=np.sqrt(1-box['radius']**2/np.sum(cores**2,axis=1))
    def ray(uv):
        return unit(center+uv[0]*su+uv[1]*sv-lamp)
    def sweep(n,a,b):
        return np.arctan2(n@np.cross(a,b),a@b)
    total=0.; curved=0; maxerr=0
    fans=0.
    g,w=leggauss(18)
    for row in data['rows']:
        uv=np.array(row['uv']);o=ray(uv.mean(axis=0))
        for a,b in zip(uv,np.roll(uv,-1,axis=0)):
            total+=triang(o,ray(a),ray(b))
        for co in row['arcs']:
            pol=np.array(co)
            def direction(t):
                xx,yy,ww=pol@np.array([1,t,t*t])
                return ray((xx/ww,yy/ww))
            a,m,b=map(direction,(-1,0,1))
            val=triang(o,a,b)
            # Lines on the wall are great circles. For a true corner arc use
            # its physical tangent sphere and the two half-sweeps to unwrap.
            if np.linalg.norm(pol[:2,2])>0 or pol[2,2]!=0:
                probes=np.stack([direction(t) for t in np.linspace(-1,1,9)])
                errors=np.max(abs(probes@axes.T-cosines),axis=0)
                k=np.argmin(errors)
                if errors[k]<1e-12:
                    ax=axes[k];c=cosines[k]
                    pa,pm,pb=[unit(v-ax*(ax@v)) for v in (a,m,b)]
                    val+=(1-c)*(sweep(ax,pa,pm)+sweep(ax,pm,pb))-triang(ax,a,b)
                    curved+=1;maxerr=max(maxerr,float(errors[k]))
                else:
                    assert abs(a@np.cross(m,b))<1e-13
            total-=val
        # Independent finite area integration of the positive and negative curved fans.
        edges=[(1,np.stack(((a+b)/2,(b-a)/2,np.zeros(2)),axis=1),np.array([1.,0.,0.]))
               for a,b in zip(uv,np.roll(uv,-1,axis=0))]
        edges += [(-1,np.array(p[:2]),np.array(p[2])) for p in row['arcs']]
        base=center+uv.mean(axis=0)[0]*su+uv.mean(axis=0)[1]*sv
        for sign,p,d in edges:
            v=np.stack((np.ones_like(g),g,g*g));dv=np.stack((0*g,np.ones_like(g),2*g))
            coords=(p@v)/(d@v);dc=(p@dv-coords*(d@dv))/(d@v)
            pt=center+coords[0,:,None]*su+coords[1,:,None]*sv
            tangent=dc[0,:,None]*su+dc[1,:,None]*sv
            vec=pt-base
            area=vec[:,0]*tangent[:,1]-vec[:,1]*tangent[:,0]
            t=(1+g)/2
            rad=base-lamp+t[None,:,None]*vec[:,None,:]
            fans+=sign*(w*area)@((lamp[2]-center[2])/np.linalg.norm(rad,axis=2)**3)@(w*t/2)
    # The physical wall chart is viewed from the opposite side of its x,y orientation.
    assert abs(-total-fans)<3e-13
    return float(-total),float(fans),curved,maxerr

def exchange(A,B,h):
    def edges(rect):
        for normal in (0,1):
            for sign in (-1,1):
                yield normal,sign,rect[normal][int(sign>0)],rect[1-normal]
    def H(v,c):
        return .5*(v*v-c*c)*np.log(c*c+v*v)-1.5*v*v+2*c*v*np.arctan(v/c)
    out=0.
    for i,s,u,(a,b) in edges(A):
        for j,t,v,(c,d) in edges(B):
            if i!=j:continue
            l=np.hypot(h,u-v)
            out-=s*t*(H(b-c,l)-H(a-c,l)-H(b-d,l)+H(a-d,l))/(4*np.pi)
    return out

def run(filename):
    omega,fan,ncurved,err=native_lamp()
    W=[[-3.4,3.4],[0,3.7]]
    p1=[[-.61,.25],[.96,2.92]];p2=[[.25,1.11],[.96,2.92]]
    rp,rw=.92,.82
    V=6.8*3.7/rw+.86*1.96*(1+1.05**2)/rp-2*(exchange(W,p1,.04)+1.05*exchange(W,p2,.04))
    b=30*omega
    # An independent verification of the residual port Hc=v and its reciprocal
    # under the finite-control model, including recovery on both interior faces.
    with np.load(filename) as f:
        pa,wa=f['pa'],f['wa'];A=f['A'];G=f['G']
        vp=(1+.05*(f['p'][:,0]>=.25))*np.sqrt(pa)
        vw=np.ones(len(f['w']))*np.sqrt(wa)
        cp=vp-rp*(A.T@vw);cw=vw-rw*(A@vp)
        y=G@(cp+rp*(A.T@cw));z=cw+rw*A@y
        bdisc=vp@np.zeros_like(vp)/rp+vw@(np.sqrt(wa)*f['direct'])/rw
        baseline=cp@f['p0']/rp+cw@f['w0']/rw
        Vdisc=cp@vp/rp+cw@vw/rw
        res=max(np.max(abs(y-vp))/np.sqrt(pa),np.max(abs(z-vw))/np.sqrt(wa))
        assert res<5e-13 and abs(bdisc-baseline)<5e-13
    gain=.01
    return dict(solid_angle=omega,area_oracle=fan,corner_subarcs=ncurved,
        checked_circle_residual=err,baseline_readout=b,self_readout=V,gain=gain,
        left_paper_and_wall_increment=gain*b/(1-gain*V),
        right_paper_increment=1.05*gain*b/(1-gain*V),
        midpoint_oracle=dict(b=bdisc,m=Vdisc,max_unit_profile_error=res,dual_abs_error=abs(baseline-bdisc)))
if __name__=='__main__': print(json.dumps(run(sys.argv[1]),indent=2))
