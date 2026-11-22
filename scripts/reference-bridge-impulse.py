# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy","scipy"]
# ///
"""Independent fourth-order spatial differences on the periodic 3D capillary bridge."""
import argparse
import importlib
import json
from pathlib import Path
import numpy as np
from scipy import ndimage
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

base=importlib.import_module('reference-capillary-split')


def run(n, trace=False):
    dx=2*np.pi/n
    x=(np.arange(n)-n//2)[:,None,None]*dx
    y=(np.arange(n)-n//2)[None,:,None]*dx
    z=np.arange(n//2+1)[None,None,:]*dx
    shape=2.003+.7*(1-np.cos(x))-.4*(1-np.cos(x))**2-.2*(2-np.cos(y)-np.cos(z))
    state=np.stack([shape,np.zeros_like(shape)])
    def derivative(f,axis,stencil):
        return ndimage.correlate1d(f,stencil,axis=axis,mode='mirror' if axis==2 else 'wrap')
    def rhs(f):
        rho,phi=f
        out=np.zeros_like(f)
        w=rho-2;out[1]=-4*w*(w*w-1)
        for axis in range(3):
            v=derivative(phi,axis,base.FIRST/dx)
            flux=rho*v
            out[0]-=base.derivative_odd(flux,axis,dx) if axis==2 else derivative(flux,axis,base.FIRST/dx)
            out[1]+=.1*derivative(rho,axis,base.SECOND/dx**2)-.5*v*v
        return out
    def step(s,dt):
        a=rhs(s);b=rhs(s+dt*a/2);c=rhs(s+dt*b/2);d=rhs(s+dt*c)
        return s+dt/6*(a+2*b+2*c+d)
    def measure(s):
        rho,phi=s; full=rho[:,:,np.abs(np.arange(-n//2,n//2))]
        center=n//2
        line=CubicSpline(x[:,0,0],rho[:,center,0]);gap=0.
        if line(0)<2:
            gap=brentq(lambda u:line(u)-2,0,np.pi/2)-brentq(lambda u:line(u)-2,-np.pi/2,0)
        def integral(v):return dx**3*(2*v.sum()-v[:,:,0].sum()-v[:,:,-1].sum())
        vy=derivative(phi,1,base.FIRST/dx)
        counts=[]
        for threshold in [1.998,2.,2.002]:
            phase=full>threshold
            assert not any(phase.take(0,axis=i).any() for i in range(3))
            counts.append(ndimage.label(phase)[1])
        return dict(center=float(line(0)),gap=float(gap),mass=float(integral(rho)),counts=counts,
                    right_vy=float(vy[3*n//4,center,0]),left_vy=float(vy[n//4,center,0]),momentum_y=float(integral(rho*vy)))
    def probes(s):
        rho,phi=s
        line=CubicSpline(x[:,0,0],rho[:,n//2,0])
        gap=brentq(lambda u:line(u)-2,0,np.pi/2)-brentq(lambda u:line(u)-2,-np.pi/2,0)
        # Same centered derivative as measure(), evaluated at the two probes.
        vy=np.array([base.FIRST@phi[i,n//2-2:n//2+3,0]/dx for i in (n//4,3*n//4)])
        return gap,vy
    obs={'initial':measure(state)}
    block=max(8,int(np.ceil(.04/(.16*dx**2))))
    if trace:block=10*((block+9)//10)
    h=.04/block
    crossing=None
    for i in range(3*block):
        old=state[0,n//2,n//2,0];state=step(state,h);new=state[0,n//2,n//2,0]
        if old>=2>new:crossing=(i+(old-2)/(old-new))*h
    obs['split']=measure(state);baseline=state.copy()
    state[1]+=.24*np.sin(y)*((1+np.sin(x))/2)**4
    obs['kick']=measure(state)
    if trace:obs['trace']=[]
    for tick in range(block+1):
        if trace and tick%(block//10)==0:
            gap,vy=probes(state);control_gap,quiet=probes(baseline)
            obs['trace'].append(dict(time=.12+tick*h,gap=gap,control_gap=control_gap,
                                     left=float(vy[0]-quiet[0]),right=float(vy[1]-quiet[1])))
        if tick<block:state=step(state,h);baseline=step(baseline,h)
    obs['after']=measure(state);obs['untouched']=measure(baseline)
    return dict(n=n,dt=h,crossing=crossing,**obs)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('output');p.add_argument('n',nargs='+',type=int)
    p.add_argument('--trace',action='store_true');args=p.parse_args()
    results=[]
    for size in args.n:
        results.append(run(size,args.trace));print(json.dumps(results[-1]),flush=True)
        Path(args.output).write_text(json.dumps(results,indent=2)+'\n')
