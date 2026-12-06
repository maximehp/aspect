"""Colour witnesses behind the eye test reflected alpha and dielectric paths."""
from pathlib import Path
import os,sys
import json,subprocess,tempfile
import numpy as np
from PIL import Image
engine=Path(os.environ.get('ASPECT_ENGINE',Path(__file__).resolve().parent/'engine/world')).resolve()
hard='--hard-rays' in sys.argv
profile='--hard-rays' if hard else '--legacy-packet'
with tempfile.TemporaryDirectory() as work:
    d=Path(work)
    # Camera sees a mirror. A red alpha card and a blue emitter are behind it.
    vertices=[[x,y,z,0,0,1,0,0] for z in (0,2,3,-1) for x,y in [(-8,-8),(8,-8),(8,8),(-8,8)]]
    np.array(vertices,'<f4').tofile(d/'vertices.bin')
    np.array([[j*4+k for k in [0,1,2,0,2,3]] for j in range(4)],'<u4').tofile(d/'indices.bin')
    draws=[dict(first=6*j,count=6,material=j,object=0) for j in range(4)]
    materials=[dict(base=[1,1,1,1],metallic=int(j==0),roughness=.1,cutoff=-1,emissive=c)
               for j,c in enumerate(([0]*3,[1,0,0],[0,0,1],[0,1,0]))]
    pose=dict(eye=[0,0,1],forward=[0,0,-1],right=[.5,0,0],up=[0,.28125,0],ambient=[0]*3,tint=[1]*3,
              offsets=[[0]*3],lights=[dict(position=[1,1,1],power=[0]*3)])
    (d/'frames.json').write_text(json.dumps([pose]))
    compact=False
    def test(name,active,channel):
        (d/'scene.json').write_text(json.dumps(dict(instances=compact,draws=active,materials=materials)))
        subprocess.run([engine,profile,'--scene',d/'scene.json','--out',d/name,'--bypass','--reflect','--glass','--capture'],
                       stdout=subprocess.DEVNULL,check=True)
        with Image.open(d/name/'000000.png') as im:a=np.array(im.convert('RGB'))
        center=a[1080,1920]
        print(name,center.tolist())
        assert center[channel]>200 and np.argmax(center)==channel
        return a
    test('opaque',draws,0)
    materials[1].update(cutoff=.5,texture='hole.png')
    Image.new('RGBA',(2,2),(255,255,255,0)).save(d/'hole.png')
    cut=test('cut',draws,2)
    assert np.array_equal(cut,test('absent',[draws[i] for i in [0,2,3]],2))
    materials[0].update(metallic=0,transmission=1,ior=1.5)
    test('through',draws,1)
    # Reuse the same local sheet in four affine placements. The flipped rear
    # placement uses reversed indices, just as in the glTF importer.
    np.array(vertices[:4],'<f4').tofile(d/'vertices.bin')
    np.array([0,1,2,0,2,3,0,2,1,0,3,2],'<u4').tofile(d/'indices.bin')
    placed=[dict(first=6 if i==3 else 0,count=6,material=i,object=i,
                 affine=[[-1 if i==3 else 1,.25,.3,0],[0,1.25,.4,0],[0,0,2,z]])
            for i,z in enumerate((0,2,3,-1))]
    pose['offsets']=[[0]*3 for _ in placed]
    (d/'frames.json').write_text(json.dumps([pose]))
    compact=True
    materials[0].update(metallic=1,transmission=0)
    materials[1].update(cutoff=-1,texture=None)
    test('placed-opaque',placed,0)
    materials[1].update(cutoff=.5,texture='hole.png')
    test('placed-cut',placed,2)
    materials[0].update(metallic=0,transmission=1)
    test('placed-through',placed,1)
    # A lamp above and to the right lights the centre of a white floor.
    # Move a small blocker across its ray, staying outside the camera ray.
    materials[0].update(transmission=0,roughness=1)
    materials[1].update(cutoff=-1,texture=None,emissive=[0]*3)
    pose['lights']=[dict(position=[2,0,2],power=[8]*3)]
    placed[1]['affine']=[[.03,0,0,1],[0,.03,0,0],[0,0,.03,1]]
    clear=dict(pose,offsets=[[0]*3,[0,1,0],[0]*3,[0]*3])
    (d/'frames.json').write_text(json.dumps([pose,clear]))
    (d/'scene.json').write_text(json.dumps(dict(instances=True,draws=placed[:2],materials=materials)))
    for mode in (('--hard-rays',) if hard else ('--layered','--query-maps')):
        out=d/mode[2:]
        subprocess.run([engine,profile,'--scene',d/'scene.json','--out',out,'--bypass',mode,
                        '--capture'],stdout=subprocess.DEVNULL,check=True)
        with Image.open(out/'000000.png') as blocked, Image.open(out/'000001.png') as lit:
            assert max(blocked.getpixel((1920,1080))[:3])==0
            assert min(lit.getpixel((1920,1080))[:3])>80
    print('Placed camera, reflected cutout, transmitted emitter and moving light blocker passed')
    # Oblique air/glass/air slab with a small emitter only on the twice-bent
    # centre ray. Omitting either interface or applying the position matrix
    # to the normal misses it. Shared front/back geometry has opposite sides.
    import math
    t=.6
    gain=math.sqrt(1+t*t)
    sin_glass=t/gain/1.5
    landing=t+.3*sin_glass/math.sqrt(1-sin_glass**2)+1.7*t
    materials[0].update(transmission=1)
    slab=[dict(first=0,count=6,material=0,object=0,
               affine=[[sign,.15,.7,0],[.1*sign,1.2,.2,0],[0,0,2*sign,z]])
          for sign,z in [(1,0),(-1,-.3)]]
    slab.append(dict(first=0,count=6,material=3,object=0,
                     affine=[[.003,0,0,landing],[0,1,0,0],[0,0,1,-2]]))
    pose.update(forward=[t/gain,0,-1/gain],right=[.5/gain,0,.5*t/gain],
                lights=[dict(position=[1,1,1],power=[0]*3)])
    (d/'frames.json').write_text(json.dumps([pose]))
    test('placed-slab',slab,1)
