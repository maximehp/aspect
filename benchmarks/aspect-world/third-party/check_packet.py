"""Native orientation, cutout, motion and point-energy controls. Requires GODOT."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from PIL import Image


def check(p):
    # A two metre square at z=-2 spans x=1380..2459, y=540..1619.
    corners = [(-1,-1),(1,-1),(1,1),(-1,1)]
    np.array([[x,y,-2,0,0,1,(1+x)/2,(1-y)/2] for x,y in corners],
             '<f4').tofile(p/'vertices.bin')
    np.array([0,1,2,0,2,3],'<u4').tofile(p/'indices.bin')
    rgba = np.full((64,64,4),255,np.uint8)
    rgba[:16,:16,3] = 0
    Image.fromarray(rgba).save(p/'base.png')
    # Top half flat. Bottom half leans along positive texture v (down).
    normals = np.full((64,64,3),[128,128,255],np.uint8)
    normals[40:] = [128,218,218]
    Image.fromarray(normals).save(p/'normal.png')
    material = dict(base=[1]*4,metallic=0,roughness=1,cutoff=.5,
                    texture='base.png',normal='normal.png',normalScale=1)
    scene = dict(materials=[material],draws=[dict(first=0,count=6,material=0,object=0)])
    (p/'scene.json').write_text(json.dumps(scene))
    frames = []
    for y,x in [(0,0),(-2,0),(2,0),(0,1)]:
        lights = [dict(position=[0,0,0],power=[0]*3)]*2
        lights.append(dict(position=[0,y,0],power=[4]*3))
        frames.append(dict(eye=[0]*3,right=[16/9,0,0],up=[0,1,0],forward=[0,0,-1],
                           lights=lights,ambient=[0]*3,tint=[1]*3,offsets=[[x,0,0]]))
    (p/'frames.json').write_text(json.dumps(frames))
    subprocess.run([sys.executable,Path(__file__).with_name('run.py'),p,'fast','capture',
                    p/'out','--poses','0,1,2,3'],check=True)
    a,b,c,d = [np.asarray(Image.open(p/'out'/f'{i:06}.png'))[:,:,0].astype(int)
               for i in range(4)]
    # At centre I/r²=1, diffuse radiance near 1/pi maps to code 164.
    assert abs(a[1080,1920]-164)<=3
    assert a[650,1500]==0 and a[650,2320]>80
    assert b[1420,1920]>c[1420,1920]+70
    assert a[1080,1550]>100 and d[1080,1550]==0 and d[1080,2700]>80


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp))
