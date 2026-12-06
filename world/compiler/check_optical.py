"""Independent interval arithmetic checks and opt-in native regression. No timing."""
from pathlib import Path
import argparse
import json
import subprocess
import tempfile

import numpy as np
from PIL import Image


def display(x):
    t = (1.65 * np.maximum(x, 0)) ** 1.24
    return 255 * (t / (.74 + t)) ** (1 / 2.2)


def intervals():
    # Test signed lobes, dark thresholds, bright highlights, saturation and
    # almost axial normals. Interpolation is positive on the full unit cube.
    rng = np.random.default_rng(516)
    n = 8192
    xyz = rng.random((n, 1, 3))
    corner = (np.arange(8)[:, None] >> np.arange(3)) & 1
    w = np.prod(np.where(corner, xyz, 1-xyz), axis=2)
    f = (rng.normal(size=(n, 8, 6, 3)) *
         np.exp(rng.uniform(-12, 8, (n, 1, 1, 1)))).astype('f2').astype('f8')
    env = np.sum(w * np.abs(f).max(axis=(2,3)), axis=1)
    g = np.einsum('nc,ncij->nij', w, f)
    norm = rng.normal(size=(n,3))
    norm[::2,:2] *= .001
    norm /= np.linalg.norm(norm,axis=1)[:,None]
    h = norm**2
    j = h.argmax(1)
    sample = g[np.arange(n)[:,None], 2*np.arange(3)+(norm<0)]
    c = rng.normal(size=(n,3))
    other = rng.uniform(-.1, .5, (n,3))
    terms = h[:,:,None]*sample
    all_rgb = other+c*terms.sum(1)
    center = other+c*terms[np.arange(n),j]
    tail = h.copy()
    tail[np.arange(n),j] = 0
    radius = np.abs(c)*(env*tail.sum(1))[:,None]
    lo, hi = display(center-radius), display(center+radius)
    actual = display(all_rgb)
    if np.any(actual<lo-1e-8) or np.any(actual>hi+1e-8):
        raise ValueError('signed interval violation')
    for limit in (1,4):
        take = (hi-lo+.02<=limit).all(1)
        if not take.any() or take.all() or np.max(abs(actual-display(center))[take])>limit:
            raise ValueError('bad omission decision')


def fixture(root):
    # Oblique shading normal over planar floor. Moving curved cutout and
    # metallic patch keep the conventional reader active in the same pass.
    verts, idx, draws = [], [], []
    for m,(x,z,size) in enumerate([(0,3,4),(-.70,2,.35)]):
        j = len(verts)
        for y in (-size,size):
            for u in (-size,size):
                verts.append([x+u,y,z,.17,.1,-1,0,0])
        draws.append(dict(material=m,object=0,first=len(idx),count=6))
        idx += [j+k for k in [0,1,2,2,1,3]]
    np.array(verts,'<f4').tofile(root/'vertices.bin')
    np.array(idx,'<u4').tofile(root/'indices.bin')
    materials = [dict(base=[.8,.5,.1,1],metallic=m,roughness=.31,cutoff=-1)
                 for m in (0,1)]
    shape = dict(center=[.4,0,2],u=[.5,.1,0],v=[.05,.5,0],inner=.65,
                 material=0,object=1)
    scene = dict(draws=draws,materials=materials,ellipses=[shape])
    poses = [dict(eye=[-t,0,0],forward=[0,0,1],right=[1,0,0],up=[0,.5625,0],
                  lights=[dict(position=[t,.3,0],power=[2+t,5,4-t])],
                  ambient=[.02,.05,.1],tint=[.8+t,.6,.8-t],offsets=[[0,0,0],[t,0,0]])
             for t in (0,.18,0)]
    (root/'scene.json').write_text(json.dumps(scene))
    (root/'frames.json').write_text(json.dumps(poses))


def native(exe):
    with tempfile.TemporaryDirectory() as d:
        root = Path(d)
        fixture(root)
        def run(tag,flags):
            out = root/tag
            subprocess.run([exe,'--legacy-packet','--scene',root/'scene.json','--out',out,'--capture',
                            '--auto','--reflect','--ordered-landings','--shadow-size','128',*flags],
                           check=True,stdout=subprocess.DEVNULL)
            images=[]
            for i in range(3):
                with Image.open(out/f'{i:06}.png') as im:
                    if im.size != (3840,2160):
                        raise ValueError('extent')
                    images.append(np.array(im.convert('RGB')))
            if not np.array_equal(images[0],images[2]) or np.array_equal(images[0],images[1]):
                raise ValueError('motion or reversal')
            return images[:2]
        reference = run('base',[])
        bound = run('prebound',['--optical-effort','1'])
        exact = run('full',['--optical-effort','2'])
        approx = run('reduced',['--optical-effort','2','--optical-error','4','--optical-counts'])
        m=json.loads((root/'reduced/optical.json').read_text())
        if not (m['admitted_draws'] and m['fallback_draws'] and m['bounded_skips']
                and 0<m['field_reads']<3*m['field_calls']):
            raise ValueError(m)
        for a,p,b,c in zip(reference,bound,exact,approx):
            if max(abs(x.astype('i2')-b).max() for x in (a,p))>1 or abs(c.astype('i2')-b).max()>4:
                raise ValueError('display guard')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--world',type=Path)
    args=p.parse_args()
    intervals()
    if args.world:
        native(args.world.resolve())
    print('Optical checks passed', 'including GPU' if args.world else '(CPU only)')
