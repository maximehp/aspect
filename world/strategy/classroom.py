"""Run with ordinary Python. Launch Blender only inside verified disposable input."""
from pathlib import Path
import os, subprocess, sys

URL = 'https://download.blender.org/demo/test/classroom.zip'
SHA = '0f0ecc58d45f12b2f4272a53e2d8e69135518e16e956b118f10c20d8dcfdf5e6'


def launch():
    import hashlib, shutil, tempfile, urllib.request, zipfile
    blender = os.environ.get('BLENDER', '/Applications/Blender.app/Contents/MacOS/Blender')
    with tempfile.TemporaryDirectory() as d:
        archive = Path(d, 'scene.zip')
        with urllib.request.urlopen(URL) as src, archive.open('wb') as dst:
            shutil.copyfileobj(src, dst)
        if hashlib.sha256(archive.read_bytes()).hexdigest() != SHA:
            raise ValueError('unexpected Classroom release')
        with zipfile.ZipFile(archive) as z:
            z.extractall(d)
        for step in ('light', 'support'):
            subprocess.run([blender, '-b', '--factory-startup', '-Y', 'classroom/classroom.blend',
                            '--python-exit-code', '1', '-P', str(Path(__file__).resolve()), '--', step],
                           cwd=d, check=True)


if '--' not in sys.argv:
    launch()
    sys.exit()

import bpy
import numpy as np
from mathutils import Vector
from mathutils.bvhtree import BVHTree

scene = bpy.context.scene
lamp = scene.objects['blackBoard_light']
scene.render.resolution_x = 3840
scene.render.resolution_y = 2160
scene.render.resolution_percentage = 100


def support():
    graph = bpy.context.evaluated_depsgraph_get()
    verts, faces, cast = [], [], []
    lights, meshes = [], 0
    # Geometric screen. Pinhole and viewport geometry. Treat complex
    # shadow materials as absent and visible camera meshes as opaque.
    omit = {'BSDF_GLASS', 'BSDF_TRANSPARENT', 'BSDF_REFRACTION', 'GROUP',
            'HOLDOUT', 'BSDF_TRANSLUCENT'}
    for inst in graph.object_instances:
        obj = inst.object
        if obj.type == 'LIGHT':
            lights.append((obj.data.type, obj.data.use_shadow))
        if obj.type != 'MESH' or obj.hide_render:
            continue
        meshes += 1
        m = obj.data
        start = len(verts)
        verts.extend(inst.matrix_world @ p.co for p in m.vertices)
        ok = [not (mat and mat.use_nodes and any(n.type in omit for n in mat.node_tree.nodes))
              for mat in m.materials]
        for f in m.loop_triangles:
            tri = tuple(start + i for i in f.vertices)
            if obj.visible_camera:
                faces.append(tri)
            if obj.visible_shadow and (not ok or ok[f.material_index]):
                cast.append(tri)
    print('CLASSROOM', meshes, len(faces), len(cast), lights)
    cam = BVHTree.FromPolygons(verts, faces, all_triangles=True)
    tree = BVHTree.FromPolygons(verts, cast, all_triangles=True)
    origin = scene.camera.matrix_world.translation
    basis = scene.camera.matrix_world.to_quaternion()
    frame = scene.camera.data.view_frame(scene=scene)
    center = lamp.matrix_world.translation
    axis = lamp.matrix_world.to_quaternion()
    a = axis @ Vector((lamp.data.size, 0, 0))
    b = axis @ Vector((0, lamp.data.size_y, 0))
    normal = -(a.cross(b)).normalized()
    corners = [center + i*a + j*b for i,j in [(-.5,-.5),(.5,-.5),(.5,.5),(-.5,.5)]]

    def eye(x,y):
        d = basis @ Vector(((2*(x+.5)/3840-1)*abs(frame[0].x),
                            (2*(y+.5)/2160-1)*abs(frame[0].y), frame[0].z))
        p,n,_,_ = cam.ray_cast(origin, d.normalized())
        if p is None:
            return None
        if n.dot(d)>0:
            n = -n
        p = p + .00005*n
        if (p-center).dot(normal)<=0 or max((q-p).dot(n) for q in corners)<=0:
            return None
        return p,n

    def block(p,q):
        d = q-p
        return tree.ray_cast(p,d.normalized(),max(0,d.length-.00002))[2]

    # Every emitter corner must lie strictly beyond the triangle plane.
    # Then a projected edge half-space is linear over this rectangular lamp.
    def clips(p, index):
        if index is None:
            return None
        x,y,z = [verts[i] for i in cast[index]]
        n = (y-x).cross(z-x)
        if n.length==0 or any(n.dot(p-x)*n.dot(q-x)>=0 for q in corners):
            return None
        planes = []
        for l,r,t in [(x,y,z),(y,z,x),(z,x,y)]:
            h = (l-p).cross(r-p).normalized()
            if h.dot(t-p)<0:
                h = -h
            vals = [h.dot(q-p) for q in corners]
            if max(vals)<=1e-6:
                return None
            if min(vals)<=1e-6:
                planes.append(h)
        return planes if len(planes)<=1 else None

    for side in (8,16):
        rng = np.random.default_rng(721)
        points = [center+((i+.5)/side-.5)*a+((j+.5)/side-.5)*b
                  for i in range(side) for j in range(side)]
        rows = []
        for t in rng.choice(480*270, 2048, replace=False):
            x,y = 8*int(t%480),8*int(t//480)
            e = eye(x+4,y+4)
            pilot = block(e[0],center) if e else None
            for u,v in [(0,0),(7,0),(7,7),(0,7)]:
                e = eye(x+u,y+v)
                if e is None:
                    continue
                p,_ = e
                planes = clips(p,pilot)
                hits, skip, oracle = [], [], []
                for q in points:
                    i = block(p,q)
                    hits.append(i is not None)
                    skip.append(planes is not None and all(h.dot(q-p)>1e-6 for h in planes))
                    oracle.append(i)
                missed = sum(mask and not hit for mask,hit in zip(skip,hits))
                # Oracle fraction sharing the most frequent first triangle,
                # before proof restrictions. A deeper patch could cover more.
                ids = [i for i in oracle if i is not None]
                modal = max(np.unique(ids,return_counts=True)[1],default=0)/len(points)
                rows.append((np.mean(hits),np.mean(skip),modal,missed))
        f,c,m,w = np.array(rows).T
        partial = (f > 0) & (f < 1)

        def gain(cut):
            blocked = f[partial]
            return (blocked*(1-blocked)).sum()/((blocked-cut[partial])*(1-blocked)).sum()

        print('SUPPORT side eligible clear partial blocked errors',side,len(f),sum(f==0),sum(partial),sum(f==1),sum(w))
        print('partial mean blocked, pilot, modal',*[x[partial].mean() for x in (f,c,m)])
        print('variance ratios, triples, full pilot rejects',gain(c),gain(m),sum(c[partial]>=2*f[partial]/3),sum(c==1))
        if w.any():
            raise ValueError('sampled proof disagreement')


def light():
    import time
    s = scene
    v = bpy.context.view_layer
    c = s.cycles
    assert s.name == '_mainScene' and s.frame_current == 1
    assert lamp.data.use_shadow and not s.objects['exterior_fillLight'].data.use_shadow
    # The original file animates the Cycles seed, overriding independent draws.
    curves = s.animation_data.action.fcurves
    assert [f.data_path for f in curves] == ['cycles.seed']
    curves[0].mute = True
    p = bpy.context.preferences.addons['cycles'].preferences
    p.compute_device_type = 'METAL'
    p.get_devices()
    for d in p.devices:
        d.use = d.type == 'METAL'
    assert any(d.use for d in p.devices)
    c.device = 'GPU'
    c.samples = 4
    c.use_adaptive_sampling = c.use_denoising = False
    s.render.use_persistent_data = True
    s.render.image_settings.file_format = 'OPEN_EXR'
    s.render.image_settings.color_depth = '32'
    settings = dict(max_bounces=8, diffuse_bounces=2, glossy_bounces=3,
                    transmission_bounces=6, caustics_reflective=True, caustics_refractive=True)
    assert all(getattr(c,k) == x for k,x in settings.items())
    modes = dict(full={}, board={}, direct=dict(max_bounces=0),
                 diffuse=dict(diffuse_bounces=0), glossy=dict(glossy_bounces=0),
                 transmit=dict(transmission_bounces=0),
                 caustics=dict(caustics_reflective=False, caustics_refractive=False))

    def render(seed, mode):
        for k,x in (settings | modes[mode]).items():
            setattr(c,k,x)
        c.seed = seed
        lamp.data.use_shadow = mode != 'board'
        t = time.perf_counter()
        bpy.ops.render.render()
        elapsed = time.perf_counter()-t
        assert c.seed == seed and lamp.data.use_shadow == (mode != 'board')
        return elapsed

    def read(path):
        i = bpy.data.images.load(str(Path(path).absolute()), check_existing=False)
        assert tuple(i.size) == (3840,2160)
        a = np.empty(len(i.pixels), np.float32)
        i.pixels.foreach_get(a)
        bpy.data.images.remove(i)
        return a.reshape(-1,4)[:,:3] @ np.array([.2126,.7152,.0722], dtype='f')

    print('SETTINGS', bpy.app.version_string, settings, flush=True)
    render(73,'full')
    # Time only Blender's synchronous render. Accumulate linear luminance
    # immediately and overwrite one EXR throughout the paired interventions.
    sums = {}
    for seed, reverse in [(73,False),(379,True),(509,True),(683,False)]:
        for mode in (reversed(list(modes)) if reverse else modes):
            print('TIME',seed,mode,render(seed,mode),flush=True)
            path = str(Path('single.exr').absolute())
            bpy.data.images['Render Result'].save_render(path)
            sums[mode] = sums.get(mode,0) + read(path)
    a = sums['full']
    for mode,b in sums.items():
        print('CHANGE',mode,b.sum()/a.sum(),np.abs(b-a).sum()/a.sum(),flush=True)
    v.lightgroups.add(name='board')
    lamp.lightgroup = 'board'
    v.update_render_passes()
    s.use_nodes = s.render.use_compositing = True
    tree = s.node_tree
    tree.nodes.clear()
    n = tree.nodes.new('CompositorNodeRLayers')
    for name,port in [('all','Image'),('lamp','Combined_board')]:
        node = tree.nodes.new('CompositorNodeOutputFile')
        node.base_path = os.getcwd()
        node.file_slots[0].path = name
        node.format.file_format = 'OPEN_EXR'
        node.format.color_depth = '32'
        tree.links.new(n.outputs[port],node.inputs[0])
    for seed in (73,379):
        render(seed,'full')
        a,b = read('all0001.exr'),read('lamp0001.exr')
        print('SHARE',seed,a.mean(),b.mean(),b.sum()/a.sum(),(b>.1*a).mean(),(b>.5*a).mean(),flush=True)


{'light':light, 'support':support}[sys.argv[-1]]()
