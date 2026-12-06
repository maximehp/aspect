"""Isolated incidence checks. Pass a fresh World executable with its shaders."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image


def packets():
    materials = [dict(base=[1]*4, emissive=c, metallic=0, roughness=1, cutoff=-1)
                 for c in ([1, 0, 0], [0, 1, 0])]
    shapes = [
        dict(center=[0, 0, 2], u=[.9, .15, 0], v=[.25, .56, 0],
             inner=.4, object=0, material=0),
        dict(center=[0, 0, 3], u=[1.57, 0, 0], v=[0, 1.44, 0],
             object=1, material=1)]
    frames = [dict(eye=[0, .02, 0], forward=[0, 0, 1], right=[1, 0, 0],
                   up=[0, .5625, 0], lights=[dict(position=[-dx, 0, 0], power=[0]*3)],
                   ambient=[0]*3, tint=[1]*3, offsets=[[dx, .04, 0], [0]*3])
              for dx in (0, .27)]
    return dict(materials=materials, ellipses=shapes), frames


def verify(observed, origin, span, dx, mesh):
    # Intersect rays with z=2 and z=3 independently. Exclude a tiny
    # boundary band where Metal raster quantization can change ownership.
    h, w = observed.shape
    x = (np.arange(w)+.5)*(2*span[0]/w)-span[0]
    for top in range(0, h, 64):
        strip = observed[top:top+64]
        y = span[1]-(np.arange(top, top+len(strip))[:, None]+.5)*(2*span[1]/h)
        a, b = origin[0]+2*x-dx, origin[1]+2*y-.04
        det = .9*.56-.15*.25
        r = ((.56*a-.25*b)/det)**2+((.9*b-.15*a)/det)**2
        s = 0 if mesh else ((origin[0]+3*x)/1.57)**2+((origin[1]+3*y)/1.44)**2
        expected = np.where((r >= .16) & (r <= 1), 2, np.where(s <= 1, 3, 0))
        away = (abs(r-.16) > 1e-4) & (abs(r-1) > 1e-4) & (abs(s-1) > 1e-4)
        if not np.array_equal(strip[away], expected[away]):
            raise ValueError(f'wrong front depth in rows starting at {top}')


def mirror(root, command, split=False):
    # Unfold the reflected path through a mirror at z=2. The two hidden
    # planes appear at z=5 and z=6, minus the shader's secondary origin bias.
    scene, frames = packets()
    scene['materials'].append(dict(base=[1]*4, metallic=1, roughness=.01, cutoff=-1))
    scene['draws'] = [dict(first=0, count=6, object=0, material=2)]
    scene['ellipses'] = [
        dict(center=[0, 0, -1], u=[2, 0, 0], v=[0, 2, 0], inner=.5, material=0, object=1),
        dict(center=[0, 0, -2], u=[5, 0, 0], v=[0, 5, 0], material=1, object=0)]
    if split:
        scene["firstLandings"]=True
        for b in scene["ellipses"]: b["interiorSides"]=32
    for frame, dx in zip(frames, (0, .375)):
        frame.update(eye=[0]*3, offsets=[[0]*3, [dx, 0, 0]])
    np.array([[x, y, 2, 0, 0, -1, 0, 0] for y in (-4, 4) for x in (-4, 4)],
             '<f4').tofile(root/'vertices.bin')
    np.array([0, 1, 2, 2, 1, 3], '<u4').tofile(root/'indices.bin')
    (root/'scene.json').write_text(json.dumps(scene))
    (root/'frames.json').write_text(json.dumps(frames))
    x = (np.arange(3840)+.5-1920)/1920
    for name, flags in [('auto', ['--auto', '--math-effort', '2']),
                        ('query', ['--query-maps', '--ray-donors'])]:
        if split:flags=['--layered','--ray-donors','--query-landings']
        out = root/('mirror-'+name)
        subprocess.run(command+flags+['--reflect', '--out', str(out), '--capture'],
                       check=True, stdout=subprocess.DEVNULL)
        for i, frame in enumerate(frames):
            with Image.open(out/f'{i:06}.png') as im:
                if im.size != (3840, 2160):
                    raise ValueError('unexpected mirror extent')
                rgb = np.asarray(im.convert('RGB'))
            for top in range(0, 2160, 64):
                c = rgb[top:top+64]
                y = (1080-np.arange(top, top+len(c))[:, None]-.5)/1920
                r = (4.9997*x-frame['offsets'][1][0])**2+(4.9997*y)**2
                s = (5.9997*x)**2+(5.9997*y)**2
                away = (abs(r-1) > .0002) & (abs(r-4) > .0002) & (abs(s-25) > .0005)
                expected = np.where((r >= 1) & (r <= 4), 1, np.where(s <= 25, 2, 0))
                observed = (c[:, :, 0] > 0)+2*(c[:, :, 1] > 0)
                if not np.array_equal(observed[away], expected[away]):
                    raise ValueError(f'wrong reflected domain at {name}, pose {i}, row band {top}')


    # The enclosing carrier and a smaller disk inside its hole are coplanar.
    # Rejecting one must leave the other eligible at exactly the same depth.
    scene['ellipses'][1].update(center=[0,0,-1],u=[.8,0,0],v=[0,.8,0],object=1)
    for reverse in (False,True):
        if reverse:
            scene['ellipses'].reverse()
        (root/'scene.json').write_text(json.dumps(scene))
        for query in ((True,) if split else (False,True)):
            out=root/f'tie-{reverse}-{query}'
            subprocess.run(command+['--reflect','--out',str(out),'--capture']+(['--layered','--ray-donors'] if split else [])+
                           (['--query-landings'] if query else []),check=True,stdout=subprocess.DEVNULL)
            for i,frame in enumerate(frames):
                rgb=np.asarray(Image.open(out/f'{i:06}.png').convert('RGB'))
                errors=0
                for top in range(0,2160,64):
                    c=rgb[top:top+64]
                    y=(1080-np.arange(top,top+len(c))[:,None]-.5)/1920
                    r=(4.9997*x-frame['offsets'][1][0])**2+(4.9997*y)**2
                    away=(abs(r-.64)>.0002)&(abs(r-1)>.0002)&(abs(r-4)>.0002)
                    expected=np.where((r>=1)&(r<=4),1,np.where(r<=.64,2,0))
                    observed=(c[:,:,0]>0)+2*(c[:,:,1]>0)
                    errors+=np.count_nonzero(away&(expected!=observed))
                print('coplanar mirror',reverse,query,i,errors)
                if query and errors:
                    raise ValueError('lost covered candidate in annulus hole')

def main(exe):
    scene, frames = packets()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        packet = root/'scene.json'
        packet.write_text(json.dumps(scene))
        (root/'frames.json').write_text(json.dumps(frames))
        command = [str(exe), '--legacy-packet','--scene', str(packet), '--shadow-size', '128']
        cases = [('raster', ['--layered']), ('query', ['--query-maps', '--reflect']),
                 ('mixed', ['--layered', '--ray-donors', '--math-effort', '2'])]
        for name, args in cases:
            mesh = name == 'mixed'
            if mesh:
                # The compiler may merge the ordinary opaque backdrop draws.
                # The curved annulus must retain its own analytic support.
                scene['ellipses'].pop()
                scene['draws'] = [dict(first=i, count=3, object=1, material=1) for i in (0, 3)]
                np.array([[x, y, 3, 0, 0, -1, 0, 0] for y in (-4, 4) for x in (-4, 4)],
                         '<f4').tofile(root/'vertices.bin')
                np.array([0, 1, 2, 2, 1, 3], '<u4').tofile(root/'indices.bin')
                packet.write_text(json.dumps(scene))
            out = root/name
            subprocess.run(command+args+['--out', str(out), '--capture', '--save-depth'],
                           check=True, stdout=subprocess.DEVNULL)
            if mesh:
                stats = json.loads((out/'math.json').read_text())
                if stats['merged_draws'] != 1 or stats['fallback_draws'] != 1:
                    raise ValueError('mixed scene must exercise both representations')
            for i, frame in enumerate(frames):
                dx = frame['offsets'][0][0]
                with Image.open(out/f'{i:06}.png') as im:
                    if im.size != (3840, 2160):
                        raise ValueError('unexpected camera extent')
                    red, green, _ = np.asarray(im.convert('RGB')).transpose(2, 0, 1)
                    verify(np.where(red > 0, 2, np.where(green > 0, 3, 0)),
                           frame['eye'], (1, .5625), dx, mesh)
                depth = np.fromfile(out/f'{i:06}.depth', '<f4').reshape(6, 128, 128)[4]
                labels = np.where(depth == 0, 0, np.where(np.isclose(depth, .01), 2,
                                  np.where(np.isclose(depth, .02/3), 3, -1)))
                verify(labels, frame['lights'][0]['position'], (1, 1), dx, mesh)
        scene['ellipses'][0]['v'] = scene['ellipses'][0]['u']
        packet.write_text(json.dumps(scene))
        fail = subprocess.run(command+['--out', str(root/'bad')], capture_output=True)
        if not fail.returncode or b'degenerate ellipse axes' not in fail.stderr:
            raise ValueError(f'expected degenerate axes rejection {fail.stderr!r}')
        mirror(root, command)
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        scene,frames=packets()
        scene['firstLandings']=True
        for b in scene['ellipses']:b['interiorSides']=32
        packet=root/'scene.json'
        packet.write_text(json.dumps(scene))
        (root/'frames.json').write_text(json.dumps(frames))
        command=[str(exe),'--legacy-packet','--scene',str(packet),'--shadow-size','128']
        out=root/'split'
        subprocess.run(command+['--layered','--ray-donors','--query-landings','--out',str(out),'--capture','--save-depth'],
                       check=True,stdout=subprocess.DEVNULL)
        for i,frame in enumerate(frames):
            dx=frame['offsets'][0][0]
            red,green,_=np.asarray(Image.open(out/f'{i:06}.png').convert('RGB')).transpose(2,0,1)
            verify(np.where(red>0,2,np.where(green>0,3,0)),frame['eye'],(1,.5625),dx,False)
            depth=np.fromfile(out/f'{i:06}.depth','<f4').reshape(6,128,128)[4]
            verify(np.where(depth==0,0,np.where(np.isclose(depth,.01),2,3)),
                   frame['lights'][0]['position'],(1,1),dx,False)
        mirror(root, command, True)
    print('Direct ellipse and annulus camera, point depth, mirror and invalid-input checks passed.')


if __name__ == '__main__':
    main(Path(sys.argv[1]).resolve())
