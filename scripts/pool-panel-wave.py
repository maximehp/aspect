# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "scipy", "gmsh", "threadpoolctl"]
# ///
"""Boundary-only iteration for a prescribed paddle, a linear surface and a small heaving buoy."""
import argparse
import gzip
import struct
import json
import subprocess
from pathlib import Path

import gmsh
import numpy as np
from scipy.interpolate import BarycentricInterpolator
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree
from threadpoolctl import threadpool_limits

ROOT=Path(__file__).resolve().parents[1]
RHO,G=1000.,9.81
DIRECTION=np.array([1.,.325,.475])
GAUGES=np.array([[5.85,2.15],[5.2,4.45],[12.,2.15],[8.4,3.65]])
CORK_XZ=(8.4,3.55)
SIDE,DRAFT=.06,.025


def blade(pool,h):
    outline=np.asarray(pool['outline']); span=pool['span']
    gmsh.initialize()
    try:
        gmsh.option.setNumber('General.Terminal',0);gmsh.option.setNumber('General.NumThreads',1)
        gmsh.model.add('blade');cad=gmsh.model.occ
        p=[cad.addPoint(x,y,-span/2,h) for x,y in outline]
        loop=cad.addCurveLoop([cad.addLine(a,p[(i+1)%len(p)]) for i,a in enumerate(p)])
        cad.extrude([(2,cad.addPlaneSurface([loop]))],0,0,span);cad.synchronize()
        gmsh.option.setNumber('Mesh.MeshSizeMin',h);gmsh.option.setNumber('Mesh.MeshSizeMax',h)
        gmsh.model.mesh.generate(2)
        tags,xyz,_=gmsh.model.mesh.getNodes();idx=np.argsort(tags)
        _,tri=gmsh.model.mesh.getElementsByType(2)
        v=xyz.reshape(-1,3)[idx][np.searchsorted(tags[idx],tri.reshape(-1,3))]
    finally:
        gmsh.finalize()
    center=v.mean(axis=1); normals=np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0])
    inward=np.empty_like(normals)
    for i,(x,y,z) in enumerate(center):
        if abs(abs(z)-span/2)<1e-8:
            inward[i]=[0,0,-np.sign(z)]
        else:
            edges=np.roll(outline,-1,axis=0)-outline
            ratio=np.clip(((np.array([x,y])-outline)*edges).sum(axis=1)/(edges**2).sum(axis=1),0,1)
            edge=edges[np.argmin(np.linalg.norm(outline+ratio[:,None]*edges-[x,y],axis=1))]
            inward[i]=[-edge[1],edge[0],0]
    reverse=(normals*inward).sum(axis=1)<0
    v[reverse]=v[reverse][:,[0,2,1]]
    normals[reverse]*=-1; size=np.linalg.norm(normals,axis=1)
    return v,center,normals/size[:,None],size/2


def direct_kernels(v,c,n):
    # Closed-form solid angle and edge integrals, including the self potential.
    S=np.empty((len(c),len(c))); K=np.empty_like(S)
    for i,x in enumerate(c):
        r=v-x; norm=np.linalg.norm(r,axis=2)
        a,b,d=r[:,0],r[:,1],r[:,2]
        den=norm.prod(axis=1)
        for j in range(3):
            den+=(r[:,j]*r[:,(j+1)%3]).sum(axis=1)*norm[:,(j+2)%3]
        omega=-2*np.arctan2(np.einsum('ij,ij->i',a,np.cross(b,d)),den)
        height=(-a*n).sum(axis=1);omega[abs(height)<1e-11]=0.
        val=-height*omega
        for j in range(3):
            k=(j+1)%3; edge=v[:,k]-v[:,j]; length=np.linalg.norm(edge,axis=1)
            side=np.cross(edge,n)/length[:,None];dist=(r[:,j]*side).sum(axis=1)
            val+=dist*np.log1p(2*length/(norm[:,j]+norm[:,k]-length))
        S[i]=val/(4*np.pi);K[i]=omega/(4*np.pi)
    return S,K


def image_kernels(c,n,area,length,action=None):
    # The singular free-space term is already exact. Smooth reflected kernels
    # are interpolated on the blade's bounding box. Top is Dirichlet, bottom
    # and side walls Neumann for the disturbance to each surface-potential mode.
    axes=[];basis=[]
    for d in range(3):
        nodes=np.cos(np.arange(4)*np.pi/3)
        lo,hi=c[:,d].min(),c[:,d].max();axis=(lo+hi)/2+(hi-lo)*nodes/2
        axes.append(axis);basis.append(BarycentricInterpolator(axis,np.eye(4),axis=0)(c[:,d]))
    pts=np.stack(np.meshgrid(*axes,indexing='ij'),axis=-1).reshape(-1,3)
    W=np.einsum('ia,ib,ic->iabc',*basis).reshape(len(c),-1)
    pot=np.zeros((len(pts),len(pts))); ds=np.zeros((*pot.shape,3))
    for sx in [-1,1]:
        for sz in [-1,1]:
            for ix in [-1,0,1]:
                for iz in [-1,0,1]:
                    dx=pts[:,None,0]-sx*pts[None,:,0]-2*ix*length
                    dz=pts[:,None,2]-sz*pts[None,:,2]-2*iz*5
                    if np.min(dx*dx+dz*dz)>21**2: continue
                    for sy in [1,-1]:
                        for iy in range(-16,17):
                            if (sx,sy,sz,ix,iy,iz)==(1,1,1,0,0,0):continue
                            dy=pts[:,None,1]-sy*pts[None,:,1]-4*iy
                            inv=1/np.sqrt(dx*dx+dy*dy+dz*dz)
                            sign=sy*(-1 if iy%2 else 1)
                            pot+=sign*inv
                            fac=sign*inv**3
                            ds[:,:,0]+=fac*sx*dx;ds[:,:,1]+=fac*sy*dy;ds[:,:,2]+=fac*sz*dz
    if action is not None:
        g,phi=action
        weights=area if g.ndim==1 else area[:,None]
        single=W@(pot@(W.T@(weights*g)))
        double=W@sum(ds[:,:,d]@(W.T@((n[:,d]*area).reshape(weights.shape)*phi)) for d in range(3))
        return (single-double)/(4*np.pi)
    S=(W@pot@W.T)*area/(4*np.pi)
    K=sum((W@ds[:,:,d]@W.T)*n[:,d] for d in range(3))*area/(4*np.pi)
    return S,K


def tangential_derivative(c,n):
    matrices=[np.zeros((len(c),len(c))) for _ in range(3)]
    for normal in np.unique(np.round(n,8),axis=0):
        idx=np.flatnonzero(np.linalg.norm(n-normal,axis=1)<1e-6)
        tree=cKDTree(c[idx]); _,near=tree.query(c[idx],k=min(9,len(idx)))
        for row,neighbor in zip(idx,idx[near]):
            dp=c[neighbor[1:]]-c[row]
            coeff=np.linalg.pinv(dp,rcond=1e-7)
            for d in range(3):
                matrices[d][row,neighbor[1:]]=coeff[d];matrices[d][row,row]=-coeff[d].sum()
    return [csr_matrix(a) for a in matrices]


class Pool:
    def __init__(self, cfg,length,h,cutoff,knots,free_body=False):
        self.length=length
        v,c,n,area=blade(cfg,h);self.area=area
        self.triangles=v
        self.added_derivatives=[]
        S0,K0=direct_kernels(v,c,n)
        self.gradient=tangential_derivative(c,n)
        mx,mz=np.meshgrid(np.arange(int(length*cutoff/np.pi)+1),np.arange(int(5*cutoff/np.pi)+1))
        kx=mx.ravel()*np.pi/length;kz=mz.ravel()*np.pi/5;k=np.hypot(kx,kz)
        use=(k>0)&(k<=cutoff);kx,kz,k=kx[use],kz[use],k[use]
        self.kx,self.kz=kx,kz
        self.kvals=np.column_stack([np.rint(kx*length/np.pi),np.rint(kz*5/np.pi)]).astype(int)
        self.area_modes=length*5/np.where(kx==0,1,2)/np.where(kz==0,1,2)
        self.gauges=np.cos(GAUGES[:,:1]*kx)*np.cos(GAUGES[:,1:]*kz)
        self.foot=np.cos(CORK_XZ[0]*kx)*np.cos(CORK_XZ[1]*kz)*np.sinc(kx*SIDE/(2*np.pi))*np.sinc(kz*SIDE/(2*np.pi))
        # Incident pressure on the flat underside attenuates with depth.
        # The same integral returns the reciprocal force to the surface modes.
        self.foot*=np.cosh(k*(2-DRAFT))/np.cosh(2*k)
        self.entries=[]; self.m=len(k)
        for travel in np.linspace(0,.1,knots):
            theta=.475*travel; a,b=np.cos(theta),np.sin(theta)
            R=np.array([[a,-b,0],[b,a,0],[0,0,1]])
            arm=c@R.T;xyz=cfg['origin']+arm+np.r_[DIRECTION[:2]*travel,0]
            normals=n@R.T
            Simg,Kimg=image_kernels(xyz,normals,area,length)
            x,y,z=xyz.T
            cx,sx=np.cos(x[:,None]*kx),np.sin(x[:,None]*kx)
            cz,sz=np.cos(z[:,None]*kz),np.sin(z[:,None]*kz)
            ch=np.cosh((y[:,None]+2)*k)/np.cosh(2*k)
            I=cx*cz*ch
            N=-kx*sx*cz*ch*normals[:,:1]-kz*cx*sz*ch*normals[:,2:]
            N+=k*cx*cz*np.sinh((y[:,None]+2)*k)/np.cosh(2*k)*normals[:,1:2]
            rigid=np.column_stack([normals[:,:2],arm[:,0]*normals[:,1]-arm[:,1]*normals[:,0]])
            op=K0+Kimg+np.eye(len(c))*.5
            lu=lu_factor(op,check_finite=False)
            trace=lu_solve(lu,(S0+Simg)@np.column_stack([-N,rigid]),check_finite=False)
            trace[:,:len(k)]+=I
            weighted=trace.T*area
            D=np.diag(self.area_modes*k*np.tanh(2*k))+weighted[:len(k)]@N
            D=(D+D.T)/2
            C=weighted[:len(k)]@rigid; A=weighted[len(k):]@rigid; A=(A+A.T)/2
            # p = -rho(dphi/dt + |u|²/2); convert a derivative along the
            # rotating body to the spatial derivative for independent pressure.
            # Sharp edges make squared surface gradients particularly sensitive
            # for the pure rigid-speed term. Differentiate the added kinetic
            # energy in each generalized direction instead. Only smooth images
            # and the normals change; one base-LU residual update is first-order
            # exact and keeps the centered shape derivative second-order.
            base=trace[:,len(k):]@DIRECTION
            base_columns=trace[:,len(k):] if free_body else base
            direct=(K0+.5*np.eye(len(c)))@base_columns
            derivative=[]
            for axis in range(3):
                energies=[]
                for eps in [-.002,.002]:
                    rot=theta+(eps if axis==2 else 0)
                    cs,sn=np.cos(rot),np.sin(rot)
                    rr=np.array([[cs,-sn,0],[sn,cs,0],[0,0,1]])
                    ar=c@rr.T; nr=n@rr.T
                    loc=ar+cfg['origin']+np.r_[DIRECTION[:2]*travel,0]
                    if axis<2:loc[:,axis]+=eps
                    g=nr[:,:2]@DIRECTION[:2]+DIRECTION[2]*(ar[:,0]*nr[:,1]-ar[:,1]*nr[:,0])
                    if free_body:g=np.column_stack([nr[:,:2],ar[:,0]*nr[:,1]-ar[:,1]*nr[:,0]])
                    residual=S0@g-direct+image_kernels(loc,nr,area,length,(g,base_columns))
                    moved=base_columns+lu_solve(lu,residual,check_finite=False)
                    energies.append((g.T*area)@moved)
                derivative.append(.5*(energies[1]-energies[0])/.004)
            u=np.column_stack([der@base for der in self.gradient])@R.T+normals*(rigid@DIRECTION)[:,None]
            ub=np.column_stack([1-DIRECTION[2]*arm[:,1],DIRECTION[1]+DIRECTION[2]*arm[:,0]])
            transport=(ub*u[:,:2]).sum(axis=1)-.5*(u*u).sum(axis=1)
            surface=(transport*area)@rigid
            surface[:2]+=DIRECTION[2]*np.array([-(base*area)@normals[:,1],(base*area)@normals[:,0]])
            derivative=np.asarray(derivative)
            if free_body:
                self.added_derivatives.append(derivative)
                derivative=DIRECTION@derivative@DIRECTION
            repair=derivative-surface
            self.entries.append((D,C,A,trace,R,normals,arm,rigid,repair))
        print('blade panels, surface modes, poses',len(c),len(k),knots,flush=True)

    def evaluate(self,Y,travel,speed,measure=False):
        m=self.m; eta,psi=Y[:m],Y[m:2*m]
        bdot=DIRECTION*speed; coord=np.clip(travel*10,0,1)*(len(self.entries)-1)
        lo=min(int(coord),len(self.entries)-2);frac=coord-lo
        flux=np.zeros(m);mom=np.zeros(3);corr=np.zeros(3)
        for j,w in [(lo,1-frac),(lo+1,frac)]:
            if w<1e-13:continue
            D,C,A,trace,R,normals,arm,rigid,repair=self.entries[j]
            flux+=w*(D@psi-C@bdot)
            if measure:
                mom+=w*RHO*(C.T@psi+A@bdot)
                phi=trace@np.r_[psi,bdot]
                grad=np.column_stack([der@phi for der in self.gradient])@R.T+normals*(rigid@bdot)[:,None]
                ub=np.column_stack([bdot[0]-bdot[2]*arm[:,1],bdot[1]+bdot[2]*arm[:,0]])
                term=(ub*grad[:,:2]).sum(axis=1)-.5*(grad*grad).sum(axis=1)
                value=(term*self.area)@rigid
                value[:2]+=bdot[2]*np.array([-(phi*self.area)@normals[:,1],(phi*self.area)@normals[:,0]])
                corr+=w*RHO*(value+repair*speed**2)
        load=RHO*G*SIDE**2*(self.foot@eta-Y[-2])
        out=np.r_[flux/self.area_modes,-G*eta-load*self.foot/(RHO*self.area_modes),
                  Y[-1],load/(RHO*SIDE**2*DRAFT)]
        return (out,mom,corr) if measure else out


def export_operator(model,path):
    # Export geometry and linear maps, never stroke frames. Retain signed
    # eigenvalues: the integrated horizontal pressure is an indefinite form.
    chunks=[]
    def put(array):
        a=np.asarray(array,dtype='<f4').ravel()
        chunks.append(a.tobytes())
    def compress(matrix):
        eigen,axes=np.linalg.eigh((matrix+matrix.T)/2)
        keep=abs(eigen)>np.max(abs(eigen))*2e-6
        put(eigen[keep]);put(axes[:,keep].T)
        return int(keep.sum())
    k=np.hypot(model.kx,model.kz)
    diagonal=model.area_modes*k*np.tanh(2*k)
    ranks=[]
    for D,C,A,trace,R,normals,arm,rigid,repair in model.entries:
        rank_d=compress(D-np.diag(diagonal))
        put(C@DIRECTION);put(C[:,0]);put([A[0]@DIRECTION])
        basis=np.column_stack([trace[:,:model.m],trace[:,model.m:]@DIRECTION])
        tangent=[gradient@basis for gradient in model.gradient]
        grads=[sum(R[d,j]*tangent[j] for j in range(3)) for d in range(3)]
        for d in range(3):grads[d][:,-1]+=normals[:,d]*(rigid@DIRECTION)
        wf=model.area*normals[:,0]
        H=-.5*sum(F.T@(wf[:,None]*F) for F in grads)
        body=np.column_stack([DIRECTION[0]-DIRECTION[2]*arm[:,1],DIRECTION[1]+DIRECTION[2]*arm[:,0]])
        H[-1]+=(wf*body[:,0])@grads[0]+(wf*body[:,1])@grads[1]-DIRECTION[2]*(model.area*normals[:,1])@basis
        H[-1,-1]+=repair[0]
        ranks.append([rank_d,compress(H)])
    metadata=json.dumps(dict(version=1,length=model.length,width=5,depth=2,modes=model.kvals.tolist(),ranks=ranks,
                             cork=[*CORK_XZ,SIDE,DRAFT],direction=DIRECTION.tolist())).encode()
    data=struct.pack('<I',len(metadata))+metadata+b''.join(chunks)
    Path(path).write_bytes(gzip.compress(data,compresslevel=9,mtime=0))
    print('operator ranks',ranks,'compressed bytes',Path(path).stat().st_size)

def run(model,dt,quiet=False):
    Y=np.zeros(2*model.m+2);t=x=v=0.;rows=[];frames=[]
    last_p=np.zeros(3);last_corr=np.zeros(3)
    for duration,sign in [(.18,1),(.18,-1),(.18,-1),(.18,1),(10.08,0)]:
        accel=(0 if quiet else .1/.18**2)*sign;steps=round(duration/dt);h=duration/steps
        for _ in range(steps):
            xm=x+h*v/2+accel*h*h/8;xe=x+h*v+accel*h*h/2
            vm=v+accel*h/2;ve=v+accel*h
            a=model.evaluate(Y,x,v);b=model.evaluate(Y+h*a/2,xm,vm)
            c=model.evaluate(Y+h*b/2,xm,vm);d=model.evaluate(Y+h*c,xe,ve)
            Y+=h/6*(a+2*b+2*c+d)
            t+=h;x,v=xe,ve
            _,p,corr=model.evaluate(Y,x,v,True)
            load=-(p-last_p)/h+(corr+last_corr)/2;last_p,last_corr=p,corr
            eta=Y[:model.m]
            rows.append([t,load[0],*(model.gauges@eta),Y[-2],*load[1:]])
            frames.append(eta.copy())
    return np.array(rows),np.array(frames)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('output');p.add_argument('--length',type=float,default=12)
    p.add_argument('--panel',type=float,default=.17);p.add_argument('--cutoff',type=float,default=6)
    p.add_argument('--knots',type=int,default=3);p.add_argument('--dt',type=float,default=.01)
    p.add_argument('--quiet',action='store_true');p.add_argument('--frames');p.add_argument('--operator')
    args=p.parse_args()
    cfg=json.loads(subprocess.check_output(['node','--input-type=module','-e',
       "import {pool} from './water-study/pool-stroke.js';console.log(JSON.stringify(pool))"],cwd=ROOT))
    with threadpool_limits(limits=1):
        model=Pool(cfg,args.length,args.panel,args.cutoff,args.knots)
        if args.operator:export_operator(model,args.operator)
        data,frames=run(model,args.dt,args.quiet)
        np.savetxt(args.output,data,delimiter=',',header='time,force_x,near,across,wall,cork_water,cork,force_y,torque',comments='')
        if args.frames:np.savez_compressed(args.frames,amplitudes=frames,modes=model.kvals)
        print('peak horizontal N',max(abs(data[:,1])),flush=True)
