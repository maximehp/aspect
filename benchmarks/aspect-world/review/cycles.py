"""Blender 4.5 background script. Run from the world root, see review/README.md."""
import argparse, hashlib, json, math, sys, time
from pathlib import Path
import bpy
import numpy as np
from mathutils import Vector, Matrix

p=argparse.ArgumentParser()
p.add_argument('scene',type=Path)
p.add_argument('out',type=Path)
p.add_argument('--indices',type=int,nargs='+',default=[0,1])
p.add_argument('--seeds',type=int,nargs='+',default=[2031,2032])
p.add_argument('--samples',type=int,default=4)
p.add_argument('--cpu',action='store_true')
a=p.parse_args(sys.argv[sys.argv.index('--')+1:])
a.out.mkdir(parents=True,exist_ok=False)
root=a.scene
def sha(path):
    with path.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def record(**kw):
    with (a.out/'events.jsonl').open('a') as f: print(json.dumps(kw),file=f)
s=json.loads((root/'scene.json').read_text())
if s.get('instances'):
    raise ValueError('Cycles requires the equivalent expanded packet for World instances')
frames=json.loads((root/'frames.json').read_text())
paths=['scene.json','frames.json','vertices.bin','indices.bin']
for m in s['materials']:
    paths.extend(m[k] for k in ('texture','mrTexture','emissiveTexture') if m.get(k))
record(version=bpy.app.version_string,build=bpy.app.build_hash.decode(),numpy=np.__version__,
       argv=sys.argv[sys.argv.index('--')+1:],inputs={k:sha(root/k) for k in sorted(set(paths))},script=sha(Path(__file__)))
bpy.ops.wm.read_factory_settings(use_empty=True)
scene=bpy.context.scene
r=scene.render
r.engine='CYCLES'
r.resolution_x,r.resolution_y,r.resolution_percentage=3840,2160,100
r.image_settings.file_format='OPEN_EXR'
r.image_settings.color_mode='RGB'
r.image_settings.color_depth='32'
r.use_persistent_data=True
c=scene.cycles
if not a.cpu:
    pref=bpy.context.preferences.addons['cycles'].preferences
    pref.compute_device_type='METAL'
    pref.refresh_devices()
    for d in pref.devices: d.use=d.type=='METAL'
    devices=[d.name for d in pref.devices if d.use]
    if not devices: raise RuntimeError('missing Metal')
    record(devices=devices)
    c.device='GPU'
c.samples=a.samples
c.use_adaptive_sampling=c.use_denoising=c.use_animated_seed=False
c.pixel_filter_type='BOX'
c.max_bounces=c.diffuse_bounces=c.glossy_bounces=6
c.transparent_max_bounces=32
c.sample_clamp_direct=c.sample_clamp_indirect=c.blur_glossy=0
scene.world=bpy.data.worlds.new('environment')
scene.world.use_nodes=True
bg=scene.world.node_tree.nodes['Background']
def obj(name,data):
    o=bpy.data.objects.new(name,data)
    scene.collection.objects.link(o)
    return o
cam=obj('camera',bpy.data.cameras.new('camera'))
scene.camera=cam
cam.data.sensor_fit='HORIZONTAL'
cam.data.clip_start=.001
cam.data.clip_end=10000
lights=[obj(k,bpy.data.lights.new(k,'POINT')) for k in ('key','fill')]
for l in lights: l.data.shadow_soft_size=0
tints=[]
images={}
def material(m):
    mat=bpy.data.materials.new('surface')
    mat.use_nodes=True
    n=mat.node_tree.nodes
    link=mat.node_tree.links.new
    bs=n['Principled BSDF']
    def tex(k):
        name=m.get(k)
        if not name: return None
        key=(name,k=='mrTexture')
        if key not in images:
            im=bpy.data.images.load(str((root/name).resolve()),check_existing=False)
            im.colorspace_settings.name='Non-Color' if key[1] else 'sRGB'
            im.alpha_mode='CHANNEL_PACKED'
            if min(im.size)<=0: raise ValueError(name)
            images[key]=im
        t=n.new('ShaderNodeTexImage')
        t.image=images[key]
        t.interpolation='Linear'
        t.extension='REPEAT'
        return t
    def mul(src,v):
        q=n.new('ShaderNodeVectorMath')
        q.operation='MULTIPLY'
        q.inputs[0].default_value=(1,1,1)
        if src is not None: link(src,q.inputs[0])
        q.inputs[1].default_value=v
        return q
    b=tex('texture')
    base=mul(b.outputs[0] if b else None,m['base'][:3])
    tint=mul(base.outputs[0],(1,1,1))
    tints.append(tint.inputs[1])
    link(tint.outputs[0],bs.inputs['Base Color'])
    e=tex('emissiveTexture')
    em=mul(e.outputs[0] if e else None,m.get('emissive',[0]*3))
    link(em.outputs[0],bs.inputs['Emission Color'])
    bs.inputs['Emission Strength'].default_value=1
    mr=tex('mrTexture')
    if mr:
        sep=n.new('ShaderNodeSeparateXYZ')
        link(mr.outputs[0],sep.inputs[0])
    for k,j in [('metallic',2),('roughness',1)]:
        dst=bs.inputs[k.title()]
        dst.default_value=m[k]
        if mr:
            q=n.new('ShaderNodeMath')
            q.operation='MULTIPLY'
            link(sep.outputs[j],q.inputs[0])
            q.inputs[1].default_value=m[k]
            link(q.outputs[0],dst)
    if m['cutoff']>=0:
        q=n.new('ShaderNodeMath')
        q.operation='MULTIPLY'
        q.inputs[0].default_value=1
        if b: link(b.outputs[1],q.inputs[0])
        q.inputs[1].default_value=m['base'][3]
        mask=n.new('ShaderNodeMath')
        mask.operation='LESS_THAN'
        link(q.outputs[0],mask.inputs[0])
        mask.inputs[1].default_value=m['cutoff']
        mix=n.new('ShaderNodeMixShader')
        link(mask.outputs[0],mix.inputs[0])
        link(bs.outputs[0],mix.inputs[1])
        link(n.new('ShaderNodeBsdfTransparent').outputs[0],mix.inputs[2])
        link(mix.outputs[0],n['Material Output'].inputs[0])
    return mat
mats=list(map(material,s['materials']))
v=np.fromfile(root/'vertices.bin','<f4').reshape(-1,8)
idx=np.fromfile(root/'indices.bin','<u4')
objects=[]
for j,d in enumerate(s['draws']):
    ids,inv=np.unique(idx[d['first']:d['first']+d['count']],return_inverse=True)
    vv=v[ids]
    mesh=bpy.data.meshes.new(str(j))
    mesh.from_pydata(vv[:,:3].tolist(),[],inv.reshape(-1,3).tolist())
    mesh.update()
    if mesh.validate(): raise ValueError(('invalid mesh',j))
    uv=vv[inv.reshape(-1),6:].copy()
    uv[:,1]=1-uv[:,1]
    mesh.uv_layers.new().data.foreach_set('uv',uv.ravel())
    mesh.polygons.foreach_set('use_smooth',np.ones(len(mesh.polygons),bool))
    mesh.normals_split_custom_set_from_vertices(vv[:,3:6].tolist())
    mesh.materials.append(mats[d['material']])
    objects.append((obj(str(j),mesh),d['object']))
record(triangles=sum(len(o.data.polygons) for o,_ in objects),draws=len(objects),textures=len(images))
for i in a.indices:
    f=frames[i]
    F,R,U=map(Vector,(f['forward'],f['right'],f['up']))
    axes=Matrix((R.normalized(),U.normalized(),-F.normalized())).transposed()
    if abs(axes.determinant()-1)>1e-5 or abs(R.length/U.length-16/9)>1e-5 or abs(F.length-1)>1e-5:
        raise ValueError('basis')
    cam.matrix_world=axes.to_4x4()
    cam.location=f['eye']
    cam.data.lens=cam.data.sensor_width/(2*R.length)
    for t in tints: t.default_value=f['tint']
    for o,k in objects: o.location=f['offsets'][k]
    for l,suffix in zip(lights,['','2']):
        l.location=f['light'+suffix]
        power=f['power'+suffix]
        peak=max(power) or 1
        l.data.color=[x/peak for x in power]
        l.data.energy=4*math.pi*peak
    bg.inputs[0].default_value=(*f['ambient'],1)
    bg.inputs[1].default_value=1
    bpy.context.view_layer.update()
    corners=[cam.matrix_world.to_3x3()@x for x in cam.data.view_frame(scene=scene)]
    err=max(min((p.normalized()-(F+x*R+y*U).normalized()).length for p in corners) for x in [-1,1] for y in [-1,1])
    if err>1e-5: raise ValueError('projection')
    record(frame=i,corner_error=err,eye=list(cam.location),lights=[(list(l.location),list(l.data.color),l.data.energy) for l in lights],
           tint=list(tints[0].default_value),ambient=list(bg.inputs[0].default_value),
           max_offset_error=max((o.location-Vector(f['offsets'][k])).length for o,k in objects))
    for seed in a.seeds:
        c.seed=seed
        start=time.monotonic()
        bpy.ops.render.render()
        elapsed=time.monotonic()-start
        path=a.out/f'{i}-{seed}.exr'
        bpy.data.images['Render Result'].save_render(str(path.resolve()),scene=scene)
        im=bpy.data.images.load(str(path.resolve()),check_existing=False)
        if tuple(im.size)!=(3840,2160): raise ValueError('resolution')
        px=np.empty((2160,3840,4),np.float32)
        im.pixels.foreach_get(px.ravel())
        bpy.data.images.remove(im)
        rgb=np.ascontiguousarray(px[::-1,:,:3])
        if not np.isfinite(rgb).all() or rgb.max()<=0: raise ValueError('bad radiance')
        # Keep linear float32 planes for independent replay without an EXR library.
        raw=path.with_suffix('.npy')
        np.save(raw,rgb)
        record(frame=i,seed=seed,spp=c.samples,render_seconds=elapsed,exr=sha(path),raw=sha(raw),peak=float(rgb.max()))
