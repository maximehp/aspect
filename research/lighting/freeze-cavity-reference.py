"""Prepare a finite numerical negative control BEFORE loading any attachment.
uv run --with numpy --with scipy research/lighting/freeze-cavity-reference.py output.npz
The saved inverse is for a midpoint discretization, never a continuous field.
"""
import hashlib
import importlib.util
import json
from pathlib import Path
import resource
import subprocess
import sys
from time import perf_counter

import numpy as np
from scipy.linalg import cho_factor, cho_solve

def load_strip():
    spec=importlib.util.spec_from_file_location("strip",Path(__file__).with_name("cavity-strip-studio.py"))
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def chart(bounds, n):
    axes=[lo+(np.arange(m)+.5)*(hi-lo)/m for (lo,hi),m in zip(bounds,n)]
    xy=np.stack(np.meshgrid(*axes,indexing="ij"),axis=-1).reshape(-1,2)
    weight=np.prod([(b-a)/m for (a,b),m in zip(bounds,n)])
    return xy,float(weight)

def kernel(dst,src,gap):
    # Build in strips to limit peak memory.
    result=np.empty((len(dst),len(src)))
    for i in range(0,len(dst),64):
        p=dst[i:i+64]
        r2=gap**2+(p[:,None,0]-src[:,0])**2+(p[:,None,1]-src[:,1])**2
        result[i:i+64]=(gap**2/np.pi)/r2**2
    return result

def lamp_at_wall(strip,x,y,scene):
    return strip.clear_wall(x,y,scene)*strip.rw*30*5.6/(5.6**2+(x+5.5)**2+(y-3.95)**2)**1.5

def front_drive(points):
    command="""
import fs from 'node:fs';
import {buildRoom} from './src/room.js';
import {referenceGeometry,dot} from './scripts/reference-geometry.mjs';
const scene=buildRoom({slats:1}), {faces,trace}=referenceGeometry(scene);
const target=faces.findIndex(f=>f.id==='print-paper');
console.log(JSON.stringify(JSON.parse(fs.readFileSync(0,'utf8')).map(([x,y])=>{
 const p=[x,y,-4.36],d=scene.lightPosition.map((a,k)=>a-p[k]);
 return trace(p,d,target,true)?0:.92*scene.lampRGB[0]*d[2]/dot(d,d)**1.5;
})));
"""
    return np.array(json.loads(subprocess.check_output(["node","--input-type=module","-e",command],
        input=json.dumps(points.tolist()).encode())))

if __name__=="__main__":
    start=perf_counter()
    strip=load_strip()
    scene=strip.studio(24)
    assert scene["lightPosition"]==[-5.5,3.95,1.2]
    faces={f["id"]:f for f in scene["rectangles"]}
    def bounds(face):
        center=np.array(face["center"])[:2]
        extent=np.abs(face["axisU"][:2])+np.abs(face["axisV"][:2])
        return np.stack((center-extent,center+extent),axis=1)
    wp_bounds,pp_bounds=map(bounds,(faces["north-wall"],faces["print-paper"]))
    gap=abs(faces["north-wall"]["center"][2]-faces["print-paper"]["center"][2])
    pn=(43,49); wn=(170,93)
    p,pa=chart(pp_bounds,pn); w,wa=chart(wp_bounds,wn)
    wall_source=np.zeros(len(w))
    # Direct lamp average, with true geometry at the original pose.
    for u in (np.arange(8)+.5)/8-.5:
        for v in (np.arange(8)+.5)/8-.5:
            wall_source+=lamp_at_wall(strip,w[:,0]+u*(6.8/wn[0]),w[:,1]+v*(3.7/wn[1]),scene)/64
    front=front_drive(p)
    A=kernel(w,p,gap)*np.sqrt(wa*pa)
    G=cho_solve(cho_factor(np.eye(len(p))-strip.q*(A.T@A)),np.eye(len(p)))
    base_p=G@(strip.rp*(A.T@(np.sqrt(wa)*wall_source)))
    base_w=np.sqrt(wa)*wall_source+strip.rw*(A@base_p)
    output=Path(sys.argv[1])
    np.savez(output,p=p,w=w,pa=pa,wa=wa,A=A,G=G,p0=base_p,w0=base_w,front=front,
             direct=wall_source,p_bounds=pp_bounds,w_bounds=wp_bounds,pn=pn,wn=wn,
             rp=strip.rp,rw=strip.rw,h=gap)
    checksum=hashlib.file_digest(output.open("rb"),"sha256").hexdigest()
    print(json.dumps(dict(sha256=checksum,bytes=output.stat().st_size,seconds=perf_counter()-start,
        peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        p_nodes=len(p),w_nodes=len(w),reads=["authored one-slat room","paper and wall only"],
        contents="red midpoint model, weighted A, explicit G, lamp and three baseline traces",
        precision="binary64; nodes and lamp quadrature fixed before attachment"),indent=2))
