# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy","scipy","gmsh","threadpoolctl"]
# ///
"""Advect unprojected world labels with the paddle panel trace and measure finite-solid gaps."""
import argparse
import importlib
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree
from scipy.interpolate import PchipInterpolator, CubicHermiteSpline
from threadpoolctl import threadpool_limits

panel = importlib.import_module('pool-panel-wave')


def distance(p, outline, half):
    x,y,z=p.T
    best=np.full(len(x),np.inf); inside=np.zeros(len(x),bool)
    for (a,b),(c,d) in zip(outline,np.roll(outline,-1,axis=0)):
        u,v=c-a,d-b
        t=np.clip(((x-a)*u+(y-b)*v)/(u*u+v*v),0,1)
        best=np.minimum(best,np.hypot(x-a-t*u,y-b-t*v))
        if v: inside^=((b>y)!=(d>y)) & (x<a+(y-b)*u/v)
    section=np.where(inside,-best,best); cap=abs(z)-half
    return np.hypot(np.maximum(0,section),np.maximum(0,cap))+np.minimum(0,np.maximum(section,cap))


def labels(outline,half):
    sides=[[*((1-t)*a+t*b),z] for a,b in zip(outline,np.roll(outline,-1,axis=0))
           for t in (.002,.11,.23,.47,.78,.96,.998) for z in (-half+.001,-.13,.07,half-.001)]
    tips=[[*a,z] for a in outline for z in (-half,half)]
    grid=np.array([[x,y,0] for x in np.linspace(-.56,.54,11) for y in np.linspace(-.43,.43,11)])
    caps=[[*p[:2],z] for p in grid[distance(grid,outline,half)<-.001] for z in (-half,half)]
    return np.array(sides+tips+caps)


def rotation(angle):
    c,s=np.cos(angle),np.sin(angle)
    return np.array([[c,-s,0],[s,c,0],[0,0,1]])


class PanelTrace:
    """Continuous slip on the triangular blade surface with constant extension along its normal."""
    def __init__(self, triangles, traces, states):
        self.vertices, ids = np.unique(triangles.reshape(-1,3).round(12), axis=0,return_inverse=True)
        self.faces=ids.reshape(-1,3)
        a,b,c=triangles.transpose(1,0,2)
        normals=np.cross(b-a,c-a); area=np.linalg.norm(normals,axis=1)/2
        normals/=2*area[:,None]; center=triangles.mean(axis=1)
        self.tree=cKDTree(center)
        # Every facet containing a closest point lies within this centroid radius
        # plus the point-to-surface distance. For our near-wall queries, detect a
        # too-small candidate set rather than silently dropping such a facet.
        self.radius=np.max(np.linalg.norm(triangles-center[:,None],axis=2))
        self.a=a; self.edges=np.roll(triangles,-1,axis=1)-triangles
        self.triangles=triangles; self.normals=normals
        dp=triangles[:,1:]-a[:,None];self.bary=np.linalg.pinv(dp.transpose(0,2,1))
        avg=coo_matrix((np.repeat(area,3),(self.faces.ravel(),np.repeat(np.arange(len(area)),3))),
                        shape=(len(self.vertices),len(area))).tocsr()
        avg=avg.multiply(1/np.asarray(avg.sum(axis=1))).tocsr()
        boundaries=np.round(normals,7)
        projector=np.broadcast_to(np.eye(3),(len(self.vertices),3,3)).copy()
        for i in range(len(self.vertices)):
            adj=avg.indices[avg.indptr[i]:avg.indptr[i+1]]
            ns=np.unique(boundaries[adj],axis=0)
            projector[i]-=np.linalg.pinv(ns,rcond=1e-6)@ns
        derivative=panel.tangential_derivative(center,normals)
        coord=np.clip(states[:,0]*10,0,1)*(len(traces)-1)
        self.slip=np.zeros((len(states),len(self.vertices),3))
        for pose,trace in enumerate(traces):
            w=np.maximum(0,1-abs(coord-pose))
            rows=np.flatnonzero(w>1e-12)
            if not len(rows): continue
            input_columns=np.column_stack([states[rows,7:],states[rows,4:7]])
            phi=trace@input_columns.T
            R=rotation(.0475*pose/(len(traces)-1))
            local_v=states[rows,4:6]@R[:2,:2]
            roll=states[rows,6]
            tangents=np.stack([(avg@(der@phi)).T for der in derivative],axis=2)
            tangents[:,:,0]-=local_v[:,0,None]-roll[:,None]*self.vertices[:,1]
            tangents[:,:,1]-=local_v[:,1,None]+roll[:,None]*self.vertices[:,0]
            self.slip[rows]+=w[rows,None,None]*np.einsum('vij,rvj->rvi',projector,tangents)

    def at(self,local,slip):
        distances,ids=self.tree.query(local,k=20)
        relative=local[:,None]-self.a[ids]
        bc=np.einsum('nkij,nkj->nki',self.bary[ids],relative)
        bary=np.concatenate([1-bc.sum(axis=2,keepdims=True),bc],axis=2)
        point=np.einsum('nki,nkij->nkj',bary,self.triangles[ids])
        dsq=((point-local[:,None])**2).sum(axis=2)
        dsq[bary.min(axis=2)<0]=np.inf
        for j in range(3):
            edge=self.edges[ids,j]; a=self.triangles[ids,j]
            u=np.clip(((local[:,None]-a)*edge).sum(axis=2)/(edge*edge).sum(axis=2),0,1)
            d=((a+u[:,:,None]*edge-local[:,None])**2).sum(axis=2)
            better=d<dsq
            bary[better]=0
            bary[:,:,j][better]=1-u[better];bary[:,:,(j+1)%3][better]=u[better]
            dsq=np.minimum(dsq,d)
        row=np.arange(len(local));col=dsq.argmin(axis=1)
        assert np.all(np.sqrt(dsq[row,col])+self.radius < distances[:,-1]), 'increase facet search radius'
        return np.einsum('ni,nij->nj',bary[row,col],slip[self.faces[ids[row,col]]])


def audit(wall, state, reference, steps, end_time, hz=None):
    cfg=json.loads(subprocess.check_output(['node','--input-type=module','-e',
        "import {pool} from './water-study/pool-stroke.js';console.log(JSON.stringify(pool))"],cwd=panel.ROOT))
    blob=np.load(wall); matrices=blob['trace']
    states=np.fromfile(state,'<f8').reshape(-1,matrices.shape[2]+4)
    dt=end_time/(len(states)-1); times=dt*np.arange(len(states))
    trace=PanelTrace(blob['triangles'],matrices,states)
    # Playback uses fixed physics ticks. Independently integrate material labels
    # at the requested observation cadence, splitting drive discontinuities.
    native_times=times
    if hz:
        knots=[0,.18,.36,.54,.72,6.6,end_time]
        times=np.r_[0,np.concatenate([np.linspace(a,b,max(1,int(np.ceil((b-a)*hz-1e-10)))+1)[1:]
                                      for a,b in zip(knots,knots[1:])])]
    else:
        times=native_times[::steps]
        if times[-1]<end_time-1e-10:times=np.r_[times,end_time]
    poses=CubicHermiteSpline(native_times,states[:,1:4],states[:,4:7])
    vel=poses.derivative()
    def slip(time):
        f=np.clip(time/dt,0,len(states)-1);lo=int(f);alpha=f-lo
        if alpha<1e-11 or lo==len(states)-1:return trace.slip[lo]
        return (1-alpha)*trace.slip[lo]+alpha*trace.slip[lo+1]
    ref=np.genfromtxt(reference,delimiter=',',names=True)
    ref_time=np.r_[0,ref['time']]
    ref_pose=PchipInterpolator(ref_time,np.vstack([np.zeros(3),np.stack([ref[f] for f in
                        ('paddle_x','paddle_y','paddle_roll')],axis=1)]))(times)
    # The driven pose is prescribed in both simulators. Reconstruct the analytic
    # motion between reference outputs to avoid counting interpolation as leakage.
    t0=0.;x0=v0=0.
    for sign in (1,-1,-1,1):
        mask=(times>=t0-1e-10)&(times<=t0+.18+1e-10)
        u=times[mask]-t0;acc=sign*.1/.18**2
        ref_pose[mask]=np.outer(x0+u*v0+.5*acc*u**2,panel.DIRECTION)
        x0+=v0*.18+.5*acc*.18**2;v0+=acc*.18;t0+=.18
    outline=np.array(cfg['outline']);origin=np.array(cfg['origin']);half=cfg['span']/2
    seeds=labels(outline,half);points=seeds+origin
    peak=ref_peak=slide=0.; free_peak=free_reference=0.
    for i,(start,stop) in enumerate(zip(times,times[1:])):
        j=i+1;h=stop-start;mid=(start+stop)*.5
        q0,qm,q1=poses([start,mid,stop]);v0,vm,v1=vel([start,mid,stop])
        sm=slip(mid)
        def world_velocity(p,q,v,slip):
            R=rotation(q[2]);r=p-origin-np.r_[q[:2],0.]
            vel=trace.at(r@R,slip)@R.T
            vel[:,0]+=v[0]-v[2]*r[:,1];vel[:,1]+=v[1]+v[2]*r[:,0]
            return vel
        a=world_velocity(points,q0,v0,slip(start))
        b=world_velocity(points+h*a/2,qm,vm,sm)
        c=world_velocity(points+h*b/2,qm,vm,sm)
        d=world_velocity(points+h*c,q1,v1,slip(stop))
        points=points+h/6*(a+2*b+2*c+d)
        local=(points-origin-np.r_[q1[:2],0.])@rotation(q1[2])
        qr=ref_pose[j]
        ref_local=(points-origin-np.r_[qr[:2],0.])@rotation(qr[2])
        gap=np.max(abs(distance(local,outline,half))); ref_gap=np.max(abs(distance(ref_local,outline,half)))
        slide=max(slide,np.max(np.linalg.norm(local-seeds,axis=1)))
        peak=max(peak,gap);ref_peak=max(ref_peak,ref_gap)
        if times[j]>6.600001:free_peak=max(free_peak,gap);free_reference=max(free_reference,ref_gap)
    return dict(labels=len(points),dt_s=float(max(np.diff(times))),max_gap_mm=peak*1000,max_gap_to_fem_pose_mm=ref_peak*1000,
                free_gap_mm=free_peak*1000,free_gap_to_fem_pose_mm=free_reference*1000,max_slide_mm=slide*1000)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    for key in ('wall','state','reference','output'):p.add_argument(key)
    p.add_argument('--hz',type=float);p.add_argument('--stride',type=int,default=1);p.add_argument('--end',type=float,default=10.8)
    args=p.parse_args()
    with threadpool_limits(limits=1):
        result=audit(args.wall,args.state,args.reference,args.stride,args.end,args.hz)
        print(result,flush=True);Path(args.output).write_text(json.dumps(result,indent=2)+'\n')
        assert result['max_gap_mm']<1 and result['max_gap_to_fem_pose_mm']<1
