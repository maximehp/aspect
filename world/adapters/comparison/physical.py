"""Blender 4.5, independent six-event game-packet interpretation for First Gems."""
import argparse, json, sys
from pathlib import Path
import bpy, numpy as np
from mathutils import Matrix, Vector

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('packet',type=Path)
p.add_argument('captures',type=Path)
p.add_argument('out',type=Path)
p.add_argument('--frames',type=int,nargs='+',default=[145,146,274,275])
p.add_argument('--samples',type=int,default=8)
a=p.parse_args(sys.argv[sys.argv.index('--')+1:])
a.out.mkdir()
s=json.loads((a.packet/'scene.json').read_text())
v=np.fromfile(a.packet/'vertices.bin','<f4').reshape(-1,8)
idx=np.fromfile(a.packet/'indices.bin','<u4')
bpy.ops.wm.read_factory_settings(use_empty=True)
scene=bpy.context.scene
r=scene.render
r.engine='CYCLES'
r.resolution_x,r.resolution_y,r.resolution_percentage=3840,2160,100
r.image_settings.file_format='OPEN_EXR'
r.image_settings.color_mode='RGB'
r.image_settings.color_depth='32'
r.use_persistent_data=True
pref=bpy.context.preferences.addons['cycles'].preferences
pref.compute_device_type='METAL'
pref.refresh_devices()
for d in pref.devices: d.use=d.type=='METAL'
if not any(d.use for d in pref.devices): raise RuntimeError('missing Metal')
c=scene.cycles
c.device='GPU'
c.samples=a.samples
c.use_adaptive_sampling=c.use_denoising=c.use_animated_seed=False
c.pixel_filter_type='BOX'
c.max_bounces=c.diffuse_bounces=c.glossy_bounces=6
c.sample_clamp_direct=c.sample_clamp_indirect=c.blur_glossy=0

def obj(name,data):
    o=bpy.data.objects.new(name,data)
    scene.collection.objects.link(o)
    return o

cam=obj('camera',bpy.data.cameras.new('camera'))
scene.camera=cam
cam.data.sensor_fit='HORIZONTAL'
sun=obj('sun',bpy.data.lights.new('sun','SUN'))
sun.data.angle=0
scene.world=bpy.data.worlds.new('environment')
scene.world.use_nodes=True
w=scene.world.node_tree
bg=w.nodes['Background']
env=w.nodes.new('ShaderNodeTexEnvironment')
w.links.new(env.outputs[0],bg.inputs[0])
bg.inputs[1].default_value=1
# Sample the supplied continuous horizon function independently of Metal.
W,H=2048,1024
latitude=((np.arange(H)[:,None]+.5)/H-.5)*np.pi
longitude=(.5-(np.arange(W)[None,:]+.5)/W)*2*np.pi
y=(np.cos(latitude)*np.sin(longitude))[...,None]
sky=bpy.data.images.new('radiance',W,H,float_buffer=True)
sky.colorspace_settings.name='Non-Color'
env.image=sky

def material(m):
    mat=bpy.data.materials.new('material')
    mat.use_nodes=True
    tree=mat.node_tree
    bs=tree.nodes['Principled BSDF']
    bs.inputs['Base Color'].default_value=m['base']
    bs.inputs['Roughness'].default_value=m['roughness']
    bs.inputs['Metallic'].default_value=m['metallic']
    if m.get('blend'):
        bs.inputs['Alpha'].default_value=m['base'][3]
    if m.get('texture'):
        if m['base'][:3]!=[1]*3: raise ValueError('unexpected tint')
        t=tree.nodes.new('ShaderNodeTexImage')
        t.image=bpy.data.images.load(str((a.packet/m['texture']).resolve()))
        t.image.colorspace_settings.name='sRGB'
        tree.links.new(t.outputs[0],bs.inputs['Base Color'])
    if any(m['emissive']) or m['cutoff']>=0: raise ValueError('unexpected optics')
    return mat
mats=[material(m) for m in s['materials']]
objects=[]
for d in s['draws']:
    m=s['materials'][d['material']]
    ids,inv=np.unique(idx[d['first']:d['first']+d['count']],return_inverse=True)
    vv=v[ids]
    mesh=bpy.data.meshes.new('mesh')
    mesh.from_pydata(vv[:,:3].tolist(),[],inv.reshape(-1,3).tolist())
    mesh.update()
    if mesh.validate(): raise ValueError('invalid mesh')
    uv=vv[:,6:].copy()
    if t:=m.get('triplanar'):
        # All triplanar surfaces here have axis-aligned local face normals.
        # Do not extend this reduction to blended corners.
        if np.min(np.max(abs(vv[:,3:6]),axis=1))<.99999: raise ValueError('blended triplanar')
        axis=np.argmax(abs(vv[:,3:6]),axis=1)
        x,ny,z=(vv[:,:3]*t['scale']+t['offset']).T
        uv[:,0]=np.where(axis==0,-z,x)
        uv[:,1]=np.where(axis==1,z,-ny)
    uv[:,1]=1-uv[:,1]
    mesh.uv_layers.new().data.foreach_set('uv',uv[inv.ravel()].ravel())
    mesh.polygons.foreach_set('use_smooth',np.ones(len(mesh.polygons),bool))
    mesh.normals_split_custom_set_from_vertices(vv[:,3:6].tolist())
    mesh.materials.append(mats[d['material']])
    objects.append((obj('draw',mesh),d['object']))
for i in a.frames:
    f=json.loads((a.captures/f'{i:04}.json').read_text())
    if f['ortho'] or len(f['lights'])!=1: raise ValueError('unexpected scene')
    for m,override in zip(s['materials'],f['material_overrides'],strict=True):
        if any(m[k]!=val for k,val in override.items()): raise ValueError('changing material')
    for o,j in objects:
        T=f['transforms'][j]
        o.hide_render=T is None
        if T: o.matrix_world=Matrix([*T,[0,0,0,1]])
    F,R,U=map(Vector,(f['forward'],f['right'],f['up']))
    cam.matrix_world=Matrix((R.normalized(),U.normalized(),-F.normalized())).transposed().to_4x4()
    cam.location=f['eye']
    cam.data.lens=cam.data.sensor_width/(2*R.length)
    cam.data.clip_start=f['near']
    cam.data.clip_end=f['far']
    l=f['lights'][0]
    sun.rotation_euler=Vector(l['direction']).to_track_quat('-Z','Y').to_euler()
    sun.data.energy=max(l['power'])
    sun.data.color=np.asarray(l['power'])/sun.data.energy
    k=f['sky']
    t=np.power(1-np.abs(y),.6/np.where(y>0,k['curve'],k['ground_curve']))
    L=np.where(y>0,k['zenith'],k['nadir'])*(1-t)+np.where(y>0,k['horizon'],k['ground_horizon'])*t
    sky.pixels.foreach_set(np.dstack((L,np.ones((H,W)))).astype('f4').ravel())
    sky.update()
    bpy.context.view_layer.update()
    for seed in (2031,2032):
        c.seed=seed
        bpy.ops.render.render()
        file=a.out/'frame.exr'
        bpy.data.images['Render Result'].save_render(str(file.resolve()),scene=scene)
        image=bpy.data.images.load(str(file.resolve()),check_existing=False)
        x=np.empty((2160,3840,4),np.float32)
        image.pixels.foreach_get(x.ravel())
        bpy.data.images.remove(image)
        if not np.isfinite(x).all() or x.max()<=0: raise ValueError('bad reference')
        np.save(a.out/f'{i}-{seed}.npy',x[::-1,:,:3])
        file.unlink()
