"""Independent 3D tetrahedral potential-flow reference. Run with uv run --script."""
# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "scipy", "gmsh", "threadpoolctl", "cvxopt"]
# ///
import argparse
import json
import subprocess
from pathlib import Path
from time import perf_counter

import gmsh
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from itertools import combinations
from cvxopt import cholmod, spmatrix, matrix
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
RHO, G = 1000., 9.81
CORK = np.array([8.4, 0., 3.55])
SIDE, DRAFT = .06, .025
MASS = RHO * SIDE**2 * DRAFT
DIRECTION = np.array([1., .325, .475])
GAUGES = {'near': (5.85, 2.15), 'across': (5.2, 4.45), 'wall': (12., 2.15),
          'cork_water': (8.4, 3.65)}


def fixture():
    # Share only physical input with Aspect; no fluid fields or operators.
    return json.loads(subprocess.check_output(['node', '--input-type=module', '-e',
        "import {pool} from './water-study/pool-stroke.js'; console.log(JSON.stringify(pool))"], cwd=ROOT))


def tank_mesh(pool, length, resolution, blade_scale):
    gmsh.initialize()
    try:
        gmsh.option.setNumber('General.Terminal', 0)
        gmsh.option.setNumber('General.NumThreads', 1)
        gmsh.model.add('pool')
        cad = gmsh.model.occ
        ox, oy, oz = pool['origin']
        span = pool['span']
        verts = [cad.addPoint(ox+x, oy+y, oz-span/2) for x,y in pool['outline']]
        lines = [cad.addLine(p, verts[(i+1)%len(verts)]) for i,p in enumerate(verts)]
        face = cad.addPlaneSurface([cad.addCurveLoop(lines)])
        blade = next(item for item in cad.extrude([(2,face)],0,0,span) if item[0] == 3)
        tank = cad.addBox(0,-2,0,length,2,5)
        cork = cad.addBox(CORK[0]-SIDE/2,-DRAFT,CORK[2]-SIDE/2,SIDE,DRAFT+.02,SIDE)
        cad.cut([(3,tank)],[blade,(3,cork)]); cad.synchronize()
        size = gmsh.model.mesh.field.add('MathEval')
        # Physical length scales in metres; independent unstructured meshes.
        body_dist = f'Sqrt(Max(Abs(x-{ox})-.67,0)^2+Max(Abs(y-({oy}))-.49,0)^2+Max(Abs(z-{oz})-.35,0)^2)'
        cork_dist = 'Sqrt((x-8.4)^2+y^2+(z-3.55)^2)'
        gmsh.model.mesh.field.setString(size,'F',f'Min({.65*resolution},Min({.24*resolution}+.52*Abs(y),'
            f'Min({.105*resolution*blade_scale}+.44*{body_dist},{.027*resolution}+.35*{cork_dist})))')
        gmsh.model.mesh.field.setAsBackgroundMesh(size)
        for option in ['Mesh.MeshSizeFromPoints','Mesh.MeshSizeFromCurvature','Mesh.MeshSizeExtendFromBoundary']:
            gmsh.option.setNumber(option,0)
        gmsh.model.mesh.generate(3)
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        order = np.argsort(tags)
        xyz = xyz.reshape(-1,3)[order]
        _, elem = gmsh.model.mesh.getElementsByType(4)
        tet = np.searchsorted(tags[order],elem.reshape(-1,4))
    finally:
        gmsh.finalize()
    # Remove CAD-only nodes if present.
    used, inv = np.unique(tet, return_inverse=True)
    return xyz[used], inv.reshape(tet.shape)


def boundary(tet):
    faces = np.concatenate([np.delete(tet,i,axis=1) for i in range(4)])
    _, index, counts = np.unique(np.sort(faces,axis=1),axis=0,return_index=True,return_counts=True)
    index = index[counts == 1]
    return faces[index], index % len(tet)


def positive_solve(stiffness):
    a=stiffness.tocoo()
    cv=spmatrix(a.data,a.row.astype(int),a.col.astype(int),size=a.shape)
    factor=cholmod.symbolic(cv);cholmod.numeric(cv,factor)
    def solve(rhs):
        out=matrix(rhs)
        cholmod.solve(factor,out)
        return np.asarray(out).reshape(rhs.shape)
    return solve


def shape(bary,quadratic):
    if not quadratic:return bary
    return np.r_[bary*(2*bary-1),[4*bary[i]*bary[j] for i,j in combinations(range(len(bary)),2)]]


def shape_grad(bary,grad,quadratic):
    if not quadratic:return grad
    return np.concatenate([(4*np.asarray(bary)[...,None]-1)*grad,
        np.stack([4*(bary[...,i,None]*grad[:,j]+bary[...,j,None]*grad[:,i])
                  for i,j in combinations(range(4),2)],axis=1)],axis=1)


def enrich(ref,tet,faces):
    pairs=list(combinations(range(4),2))
    endpoints=np.sort(tet[:,pairs].reshape(-1,2),axis=1)
    edges,indices=np.unique(endpoints,axis=0,return_inverse=True)
    key=edges[:,0]*len(ref)+edges[:,1]
    fp=np.sort(faces[:,list(combinations(range(3),2))],axis=2)
    mids=np.searchsorted(key,fp[:,:,0]*len(ref)+fp[:,:,1])+len(ref)
    return (np.vstack([ref,ref[edges].mean(axis=1)]),
            np.column_stack([tet,indices.reshape(len(tet),6)+len(ref)]),np.column_stack([faces,mids]))


# Degree-four Dunavant rule, weights normalized to unit area.
TRI_RULE=[(np.roll([a,a,1-2*a],i),w) for a,w in
          [(.445948490915965,.223381589678011),(.091576213509771,.109951743655322)] for i in range(3)]


def surface_sampler(points, triangles, xy):
    planes = points[triangles[:,:3]][:,:,[0,2]]
    uv = np.linalg.solve((planes[:,1:]-planes[:,:1]).transpose(0,2,1),
                         (np.array(xy)-planes[:,0])[:,:,None])[:,:,0]
    bary = np.column_stack((1-uv.sum(axis=1),uv))
    cell = np.argmax(bary.min(axis=1))
    assert bary[cell].min() > -1e-7, xy
    return triangles[cell], shape(bary[cell],triangles.shape[1]==6)


class Pose:
    def __init__(self, mesh, travel, free_cork=False, body_pose=None, energy_torque=False):
        ref, tet, faces, owner, blade, cork, top, inner, surf, origin, taper = mesh
        quadratic=tet.shape[1]==10; nd=tet.shape[1]
        q=DIRECTION*travel if body_pose is None else np.asarray(body_pose)
        angle = q[2]
        c,s = np.cos(angle),np.sin(angle)
        transformed = ref-origin
        xy = transformed[:,:2] @ np.array([[c,s],[-s,c]]) + origin[:2]+q[:2]
        xyz = ref.copy(); xyz[:,:2] += taper[:,None]*(xy-ref[:,:2])
        verts = xyz[tet[:,:4]]
        jac = verts[:,1:]-verts[:,:1]
        det = np.linalg.det(jac)
        assert det.min()>0, 'inverted moving tetrahedron'
        grad = np.linalg.inv(jac).transpose(0,2,1)
        grad = np.concatenate((-grad.sum(axis=1,keepdims=True),grad),axis=1)
        local=np.zeros((len(tet),nd,nd))
        for j in range(4):
            bary=np.full(4,(5-np.sqrt(5))/20);bary[j]=1-3*bary[j]
            deriv=shape_grad(bary,grad,quadratic)
            local+=(deriv@deriv.transpose(0,2,1))*(det/24)[:,None,None]
        K=coo_matrix((local.ravel(),(np.repeat(tet,nd,axis=1).ravel(),np.tile(tet,(1,nd)).ravel())),
                     shape=(len(xyz),len(xyz))).tocsr()
        self.ti = K[surf][:,inner]; self.tt = K[surf][:,surf]
        self.solve = positive_solve(K[inner][:,inner])
        tri = xyz[faces[:,:3]]
        center = tri.mean(axis=1)
        areas = np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2
        direction = center-verts[owner].mean(axis=1)
        areas *= np.sign(np.einsum('ij,ij->i',areas,direction))[:,None]
        B = np.zeros((len(xyz),6 if free_cork else 4))
        self.pressure=[]
        offset=np.array(origin)+np.r_[q[:2],0]
        for bary,w in TRI_RULE:
            N=shape(bary,quadratic)
            rel=np.einsum('i,fij->fj',bary,tri)-offset
            flux=np.column_stack([areas[:,:2],rel[:,0]*areas[:,1]-rel[:,1]*areas[:,0],areas[:,1]])
            if free_cork:
                flux=np.column_stack([flux,areas[:,0],areas[:,2]])
            flux[~blade,:3]=0;flux[~cork,3:]=0
            for j,val in enumerate(N):
                np.add.at(B,faces[:,j],w*val*flux)
            lambdas=np.sum((tet[owner[blade],:4,None]==faces[blade,None,:3])*bary,axis=2)
            grads=shape_grad(lambdas,grad[owner[blade]],quadratic)
            self.pressure.append((N,grads,rel[blade],w*flux[blade,:3]))
        self.lifts = self.solve(B[inner])
        self.A = B[inner].T @ self.lifts
        self.C = B[surf] - self.ti @ self.lifts
        self.inner,self.surf = inner,surf
        self.faces,self.cells = faces[blade],tet[owner[blade]]
        self.n = len(xyz)
        self.it = self.ti.T.tocsr()
        self.energy_torque_adjustment=0.
        if energy_torque:
            # Virtual rotation of the interior mesh vanishes at the pool walls
            # and free surface. Differentiate the volume stiffness at fixed
            # nodal potentials, using stationarity to eliminate d(phi)/d(angle).
            V=np.zeros_like(xyz)
            V[:,0]=-taper*(xyz[:,1]-offset[1]);V[:,1]=taper*(xyz[:,0]-offset[0])
            DV=np.einsum('tna,tnb->tab',V[tet[:,:4]],grad)
            tensor=np.trace(DV,axis1=1,axis2=2)[:,None,None]*np.eye(3)-DV-DV.transpose(0,2,1)
            phi=np.zeros(len(xyz));phi[inner]=self.lifts[:,:3]@DIRECTION
            stiffness=0.
            for j in range(4):
                bary=np.full(4,(5-np.sqrt(5))/20);bary[j]=1-3*bary[j]
                u=np.einsum('tn,tnj->tj',phi[tet],shape_grad(bary,grad,quadratic))
                stiffness+=np.sum(det/24*np.einsum('ta,tab,tb->t',u,tensor,u))
            flux_derivative=sum((phi[self.faces]@N)@(-flux[:,1]*DIRECTION[0]+flux[:,0]*DIRECTION[1])
                                for N,_,_,flux in self.pressure)
            unit_speed=np.r_[DIRECTION,np.zeros(self.A.shape[0]-3)]
            _,direct=self.field(np.zeros(len(surf)),unit_speed,True)
            self.energy_torque_adjustment=RHO*(flux_derivative-.5*stiffness)-direct[2]

    def field(self, psi, rigid, gradients=False):
        inside = -self.solve(self.it @ psi)
        surface_flux = self.tt @ psi + self.ti @ inside - self.C @ rigid
        if not gradients:
            return surface_flux, 0.
        # Bernoulli correction in a frame following each physical blade face.
        phi = np.empty(self.n); phi[self.surf]=psi; phi[self.inner]=inside+self.lifts@rigid
        correction=np.zeros(3)
        cell_phi=phi[self.cells];face_phi=phi[self.faces]
        for N,grads,arm,flux in self.pressure:
            u=np.einsum('ij,ijk->ik',cell_phi,grads)
            body=np.column_stack([rigid[0]-rigid[2]*arm[:,1],rigid[1]+rigid[2]*arm[:,0]])
            transport=(body*u[:,:2]).sum(axis=1)-.5*(u*u).sum(axis=1)
            correction+=RHO*(transport@flux)
            potential=face_phi@N
            correction[:2]+=RHO*rigid[2]*np.array([-potential@flux[:,1],potential@flux[:,0]])
        return surface_flux,correction


class Tank:
    def __init__(self,pool,length,resolution,knots,order,blade_scale,free_cork=False,extra_poses=(),energy_torque=False):
        ref,tet = tank_mesh(pool,length,resolution,blade_scale)
        faces,owner = boundary(tet)
        center = ref[faces].mean(axis=1)
        origin = np.array(pool['origin'])
        blade = (np.abs(center-origin)<[.8,.6,.34]).all(axis=1)
        cork = (np.abs(center-CORK)<[SIDE*.51,DRAFT+.001,SIDE*.51]).all(axis=1)
        top = (np.abs(ref[faces,1])<1e-8).all(axis=1)
        assert blade.sum()>20 and cork.sum()>5 and not (cork&top).any()
        if order==2:ref,tet,faces=enrich(ref,tet,faces)
        surf = np.unique(faces[top]); inner=np.setdiff1d(np.arange(len(ref)),surf)
        tri = np.searchsorted(surf,faces[top]); v=ref[faces[top,:3]]
        area=np.linalg.norm(np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0]),axis=1)/2
        assert abs(area.sum()-(5*length-SIDE**2))<1e-8
        nd=tri.shape[1]
        weights=sum(w*np.outer(shape(b,order==2),shape(b,order==2)) for b,w in TRI_RULE)
        local=area[:,None,None]*weights
        S=coo_matrix((local.ravel(),(np.repeat(tri,nd,axis=1).ravel(),np.tile(tri,(1,nd)).ravel())),
                      shape=(len(surf),len(surf))).tocsc()
        self.surface_mass=S
        self.surface_solve=splu(S).solve
        self.gauges={key:surface_sampler(ref[surf],tri,xy) for key,xy in GAUGES.items()}
        # C1 deformation in all axes. Top and wall nodes stay fixed.
        w=np.clip(1-(np.abs(ref-origin)-[.69,.50,.34])/[1.1,.45,1.0],0,1)
        taper=np.prod(w*w*(3-2*w),axis=1)
        assert np.max(taper[surf])==0 and np.min(taper[np.unique(faces[blade])])>1-1e-12
        args=ref,tet,faces,owner,blade,cork,top,inner,surf,origin,taper
        self.poses=[Pose(args,s,free_cork,energy_torque=energy_torque) for s in np.linspace(0,.1,knots)]
        self.free_poses=[self.poses[0],*[Pose(args,0,free_cork,q) for q in extra_poses]]
        self.n=len(surf)
        self.shape=[len(ref),len(tet),self.n,int(blade.sum()),int(cork.sum())]
        self.knots=knots
        self.dry=np.array([pool['bodyMass'],pool['bodyMass'],pool['inertia'],MASS,MASS,MASS])

    def evaluate(self,Y,travel,speed,measure=False):
        n=self.n
        eta,psi=Y[:n],Y[n:2*n]
        bdot=DIRECTION*speed
        coord=np.clip(travel*10,0,1)*(self.knots-1)
        lo=min(int(coord),self.knots-2); frac=coord-lo
        weights=[(self.poses[lo],1-frac),(self.poses[lo+1],frac)]
        weights=[(p,w) for p,w in weights if w>1e-12]
        cp=sum(w*(p.C.T@psi) for p,w in weights)
        A=sum(w*p.A for p,w in weights)
        cork_speed=(Y[-1]-RHO*(cp[3]+A[3,:3]@bdot))/(MASS+RHO*A[3,3])
        rigid=np.r_[bdot,cork_speed]
        flux=0.; correction=0.
        for p,w in weights:
            part,force=p.field(psi,rigid,measure)
            flux+=w*part; correction+=w*force
        deriv=np.r_[self.surface_solve(flux),-G*eta,cork_speed,-RHO*G*SIDE**2*Y[-2]]
        if measure:
            momentum=RHO*(cp+A@rigid)
            potential_flux=flux+sum(w*p.C@rigid for p,w in weights)
            self.energy=.5*(RHO*(psi@potential_flux+rigid@A@rigid+G*(eta@(self.surface_mass@eta)))+
                              MASS*cork_speed**2+RHO*G*SIDE**2*Y[-2]**2)
            self.volume=np.sum(self.surface_mass@eta)+SIDE**2*Y[-2]
            return deriv,momentum[:3],correction
        return deriv


def run(tank, dt, duration, quiet=False):
    # Align each acceleration discontinuity with an interval boundary.
    Y=np.zeros(2*tank.n+2); t=0.; data=[]
    travel=0.; speed=0.; prev_momentum=np.zeros(3); prev_correction=np.zeros(3); a=np.zeros_like(Y)
    for interval,acceleration in [(.18,1),(.18,-1),(.18,-1),(.18,1),(duration-.72,0)]:
        acceleration*=0 if quiet else .1/.18**2
        steps=round(interval/dt); h=interval/steps
        for _ in range(steps):
            mid=travel+speed*h/2+acceleration*h*h/8; end=travel+speed*h+acceleration*h*h/2
            vm=speed+acceleration*h/2; ve=speed+acceleration*h
            b=tank.evaluate(Y+h*a/2,mid,vm)
            c=tank.evaluate(Y+h*b/2,mid,vm)
            d=tank.evaluate(Y+h*c,end,ve)
            Y+=h/6*(a+2*b+2*c+d)
            t+=h; travel,speed=end,ve
            a,mom,corr=tank.evaluate(Y,travel,speed,True)
            force=-(mom-prev_momentum)/h+(corr+prev_correction)/2
            prev_momentum,prev_correction=mom,corr
            levels=[float(weights@Y[idx]) for idx,weights in tank.gauges.values()]
            data.append([t,force[0],*levels,Y[-2],*force[1:]])
            if abs(t-.72)<1e-8: stop_energy=tank.energy
    drift=abs(tank.energy-stop_energy)/max(stop_energy,1e-10)
    assert drift<1e-4 and abs(tank.volume)<1e-8,(drift,tank.volume)
    print('held energy drift, final volume residual',drift,tank.volume,flush=True)
    return np.array(data)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('output'); p.add_argument('--length',type=float,default=12)
    p.add_argument('--resolution',type=float,default=1);p.add_argument('--knots',type=int,default=3)
    p.add_argument('--dt',type=float,default=.02);p.add_argument('--duration',type=float,default=10.8)
    p.add_argument('--quiet',action='store_true');p.add_argument('--order',type=int,choices=[1,2],default=2)
    p.add_argument('--blade-scale',type=float,default=1.,help='relative local mesh size around the blade')
    args=p.parse_args()
    with threadpool_limits(limits=1):
        start=perf_counter(); tank=Tank(fixture(),args.length,args.resolution,args.knots,args.order,args.blade_scale)
        print('nodes, tets, surface DOFs, blade faces, cork faces',tank.shape,'setup s',round(perf_counter()-start,2),flush=True)
        data=run(tank,args.dt,args.duration,args.quiet)
        assert np.isfinite(data).all()
        np.savetxt(args.output,data,delimiter=',',header='time,force_x,near,across,wall,cork_water,cork,force_y,torque',comments='')
        print('elapsed s',round(perf_counter()-start,2),'peak force N',np.max(abs(data[:,1])),flush=True)
