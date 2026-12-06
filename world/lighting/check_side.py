"""A tilted shading normal must not admit point reflection through an opaque sheet."""
import json
from pathlib import Path
import struct
import sys
from PIL import Image

here=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(here.parent/'benchmark'))
from scratch import execute, managed

def check(root):
    zero=[0,0,0]
    # The shading normal points toward +X. Both front and back observers
    # see positive shading cosines for both lamp positions before sidedness.
    verts=[(-2,-2,0),(2,-2,0),(0,2,0)]
    (root/'vertices.bin').write_bytes(b''.join(struct.pack('<8f',*p,.8,0,.6,0,0) for p in verts))
    (root/'indices.bin').write_bytes(struct.pack('<3I',0,1,2))
    material=dict(base=[1]*4,metallic=0,roughness=1,cutoff=-1)
    scene=root/'scene.json'
    scene.write_text(json.dumps(dict(materials=[material],draws=[dict(first=0,count=3,material=0,object=0)])))
    frames=[dict(eye=[0,0,2*s],forward=[0,0,-s],right=[s,0,0],up=[0,9/16,0],
                 lights=[dict(position=[2*s,0,side*s],power=[5]*3)],ambient=zero,
                 tint=[1]*3,offsets=[zero]) for s in (1,-1) for side in (-1,1)]
    (root/'frames.json').write_text(json.dumps(frames))
    exe=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here.parent/'engine/world'
    execute([str(exe),'--legacy-packet','--scene',str(scene),'--out',str(root/'images'),'--capture',
             '--bypass','--layered','--shadow-size','128'],root)
    for i in range(4):
        with Image.open(root/'images'/f'{i:06}.png') as im:
            lo,hi=im.convert('RGB').crop((1918,1078,1922,1082)).getextrema()[0]
        if (i%2==0 and hi!=0) or (i%2 and lo<=0):
            raise ValueError(f'wrong sheet reflection at pose {i}, red range {lo} to {hi}')
    # Cross the perturbed tangent while remaining on the same physical side.
    # The diffuse cosine stays large throughout. Flipping the mapped normal
    # toward the eye would extinguish the front light on the last frame.
    (root/'vertices.bin').write_bytes(b''.join(
        struct.pack('<8f',*p,0,0,1,p[0],p[1]) for p in verts))
    Image.new('RGB',(16,16),(254,128,144)).save(root/'normal.png')
    material['normal']='normal.png'
    scene.write_text(json.dumps(dict(materials=[material],draws=[dict(first=0,count=3,material=0,object=0)])))
    poses=[]
    for x in (-.20,-.32):
        r=(4+x*x)**.5
        poses.append(dict(frames[1],eye=[x,0,2],forward=[-x/r,0,-2/r],right=[2/r,0,-x/r]))
    (root/'frames.json').write_text(json.dumps(poses))
    execute([str(exe),'--legacy-packet','--scene',str(scene),'--out',str(root/'mapped'),'--capture',
             '--normals','--bypass','--layered','--shadow-size','128'],root)
    for i in range(2):
        with Image.open(root/'mapped'/f'{i:06}.png') as im:
            if im.convert('RGB').getpixel((1920,1080))[0]<100:
                raise ValueError('front light lost while crossing the perturbed tangent')
    print('Opaque sheet sidedness and mapped tangent crossing passed at selected pixels.')

if __name__=='__main__':
    sys.exit(managed(check))
