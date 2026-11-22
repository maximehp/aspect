# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy","scipy","gmsh","threadpoolctl"]
# ///
"""Compile free-body momentum and integrated Bernoulli force on the calibrated paddle."""
import argparse
import gzip
import importlib
import json
from pathlib import Path
import struct
import subprocess

import numpy as np
from threadpoolctl import threadpool_limits

panels=importlib.import_module('pool-panel-wave')


def cork_added_mass(subdivisions=8):
    # Flat water is a zero-potential plane for radiation. An opposite-sign
    # image exactly enforces it over the five wetted faces of the cork.
    half=panels.SIDE/2; draft=panels.DRAFT
    faces=[([-half,-draft,-half],[2*half,0,0],[0,0,2*half],[0,1,0],subdivisions,subdivisions)]
    layers=max(2,round(draft/panels.SIDE*subdivisions))
    for sign in (-1,1):
        faces.extend([([sign*half,-draft,-half],[0,draft,0],[0,0,2*half],[-sign,0,0],layers,subdivisions),
                      ([-half,-draft,sign*half],[2*half,0,0],[0,draft,0],[0,0,-sign],subdivisions,layers)])
    triangles=[]; normals=[]
    for corner,u,v,normal,nu,nv in faces:
        u=np.array(u)/nu;v=np.array(v)/nv
        for i in range(nu):
            for j in range(nv):
                a=np.array(corner)+i*u+j*v
                for tri in ([a,a+u,a+u+v],[a,a+u+v,a+v]):
                    if np.dot(np.cross(tri[1]-a,tri[2]-a),normal)<0:tri=[tri[0],tri[2],tri[1]]
                    triangles.append(tri);normals.append(normal)
    tri=np.asarray(triangles);n=np.asarray(normals);center=tri.mean(axis=1)
    area=np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1)/2
    S,K=panels.direct_kernels(tri,center,n)
    reflect=np.array([1,-1,1])
    Si,Ki=panels.direct_kernels(tri[:,[0,2,1]]*reflect,center,n*reflect)
    traces=np.linalg.solve(.5*np.eye(len(tri))+K-Ki,(S-Si)@n[:,[0,2]])
    return (panels.RHO*(traces.T*area)@n[:,[0,2]]).diagonal().tolist()


def compile_geometry(pool, model, path, wall):
    chunks=[]; ranks=[]
    def put(a):
        chunks.append(np.asarray(a,dtype='<f4').tobytes())
    for j,(_,C,A,trace,R,n,arm,rigid,_) in enumerate(model.entries):
        put(C.T); put(A)
        tangents=[d@trace for d in model.gradient]
        grad=[sum(R[d,i]*tangents[i] for i in range(3)) for d in range(3)]
        for d in range(3): grad[d][:,-3:]+=n[:,d,None]*rigid
        # Trace each generalized component of pressure. For the pure rigid
        # contribution use the shape derivative of added kinetic energy.
        rank=[]
        for axis in range(3):
            w=model.area*rigid[:,axis]
            form=-.5*sum(F.T@(w[:,None]*F) for F in grad)
            form[-3]+=w@grad[0];form[-2]+=w@grad[1]
            form[-1]+=(w*arm[:,0])@grad[1]-(w*arm[:,1])@grad[0]
            if axis<2:
                form[-1]+=((-1 if axis==0 else 1)*model.area*n[:,1-axis])@trace
            form[-3:,-3:]=model.added_derivatives[j][axis]
            vals,axes=np.linalg.eigh((form+form.T)*.5)
            keep=abs(vals)>max(abs(vals))*2e-6
            rank.append(int(keep.sum()))
            put(vals[keep]);put(axes[:,keep].T)
        ranks.append(rank)
    meta=dict(version=1,modes=model.kvals.tolist(),length=model.length,ranks=ranks,
              mass=pool['bodyMass'],inertia=pool['inertia'],corkAdded=cork_added_mass())
    header=json.dumps(meta).encode()
    Path(path).write_bytes(gzip.compress(struct.pack('<I',len(header))+header+b''.join(chunks),mtime=0))
    if wall:
        # The audit reads the same boundary potentials used for pressure.
        np.savez(wall,triangles=model.triangles,
                 trace=np.stack([e[3].astype('f4') for e in model.entries]))
    print('pressure ranks',ranks,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('output');p.add_argument('--length',type=float,default=12)
    p.add_argument('--panel',type=float,default=.065);p.add_argument('--wall');p.add_argument('--base')
    args=p.parse_args()
    with threadpool_limits(limits=1):
        cfg=json.loads(subprocess.check_output(['node','--input-type=module','-e',
            "import {pool} from './water-study/pool-stroke.js';console.log(JSON.stringify(pool))"],cwd=panels.ROOT))
        model=panels.Pool(cfg,args.length,args.panel,10,5,free_body=True)
        compile_geometry(cfg,model,args.output,args.wall)
        if args.base:panels.export_operator(model,args.base)
