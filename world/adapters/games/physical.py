"""Cycles 4.5 reference interpretation of a live game. Run in disposable scratch."""
import argparse, json, math, sys
from pathlib import Path

import bpy
import numpy as np
from mathutils import Matrix, Vector

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('capture',type=Path)
p.add_argument('out',type=Path)
p.add_argument('--frames',nargs='+',type=int,default=[145,146,275,276])
p.add_argument('--packet',default='scene1')
p.add_argument('--samples',type=int,default=8)
p.add_argument('--seeds',nargs='+',type=int,default=[2251,2252])
p.add_argument('--art',action='store_true',help='Sensitivity control: restore authored range, decay and shadow flags.')
p.add_argument('--shell',action='store_true',help='Transfer omnidirectional source flux to the enclosing authored bulb.')
p.add_argument('--crops',action='store_true',help='High-sample plate regions only')
p.add_argument('--loss',action='store_true',help='Frame 275 adverse patch enlarged to plate crop')
p.add_argument('--direct',action='store_true',help='Suppress indirect redistribution')
p.add_argument('--prepare-only',action='store_true',help='Load the importer for an independent Blender diagnostic.')
p.add_argument('--block',action='store_true',help='Force blockers in authored falloff control')
p.add_argument('--spot-block',action='store_true',help='Only enable blockers for spots in authored falloff control')
p.add_argument('--spot-square',action='store_true',help='Only restore inverse-square spots in authored control')
p.add_argument('--point-square',action='store_true',help='Restore inverse-square points in authored control')
p.add_argument('--open-bulb',action='store_true',help='Keep point sources but omit enclosing bulbs on shadow rays')
a=p.parse_args(sys.argv[sys.argv.index('--')+1:])
a.out.mkdir(exist_ok=True)
src=a.capture/a.packet
s=json.loads((src/'scene.json').read_text())
v=np.fromfile(src/'vertices.bin','<f4').reshape(-1,8)
ix=np.fromfile(src/'indices.bin','<u4')
w=np.fromfile(src/'weights.bin',np.dtype([('j','<u2',8),('w','<f4',8)]))
bpy.ops.wm.read_factory_settings(use_empty=True)
sc=bpy.context.scene
r=sc.render
r.engine='CYCLES'
r.resolution_x,r.resolution_y,r.resolution_percentage=3840,2160,100
r.image_settings.file_format='OPEN_EXR'
r.image_settings.color_mode='RGBA'
r.image_settings.color_depth='32'
r.use_persistent_data=True
pref=bpy.context.preferences.addons['cycles'].preferences
pref.compute_device_type='METAL'
pref.refresh_devices()
for device in pref.devices:device.use=device.type=='METAL'
if not any(d.use for d in pref.devices):raise RuntimeError('missing Metal')
c=sc.cycles
c.device='GPU'
c.samples=a.samples
c.use_adaptive_sampling=c.use_denoising=c.use_animated_seed=False
c.pixel_filter_type='BOX'
c.max_bounces=c.diffuse_bounces=c.glossy_bounces=0 if a.direct else 6
c.sample_clamp_direct=c.sample_clamp_indirect=c.blur_glossy=0
sc.world=None

def obj(name,data):
    o=bpy.data.objects.new(name,data)
    sc.collection.objects.link(o)
    return o

cam=obj('eye',bpy.data.cameras.new('camera'))
sc.camera=cam
cam.data.sensor_fit='HORIZONTAL'
# Apply the same stylized camera fog to integrated radiance using Cycles depth.
sc.use_nodes=True
sc.view_layers[0].use_pass_z=True
ct=sc.node_tree
ct.nodes.clear()
rl=ct.nodes.new('CompositorNodeRLayers')
mist=ct.nodes.new('CompositorNodeMath')
mist.operation='MULTIPLY'
ct.links.new(rl.outputs['Depth'],mist.inputs[0])
trans=ct.nodes.new('CompositorNodeMath')
trans.operation='POWER'
trans.inputs[0].default_value=math.e
ct.links.new(mist.outputs[0],trans.inputs[1])
mix=ct.nodes.new('CompositorNodeMixRGB')
ct.links.new(trans.outputs[0],mix.inputs[0])
ct.links.new(rl.outputs['Image'],mix.inputs[2])
ct.links.new(mix.outputs[0],ct.nodes.new('CompositorNodeComposite').inputs[0])

def connect(tree,dst,value):
    if isinstance(value,bpy.types.NodeSocket):tree.links.new(value,dst)
    else:dst.default_value=value

def mathnode(tree,op,left,right):
    n=tree.nodes.new('ShaderNodeMath')
    n.operation=op
    connect(tree,n.inputs[0],left)
    connect(tree,n.inputs[1],right)
    return n.outputs[0]

def material(m):
    mat=bpy.data.materials.new('material')
    mat.use_nodes=True
    tree=mat.node_tree
    bs=tree.nodes['Principled BSDF']
    def texture(key):
        tex=tree.nodes.new('ShaderNodeTexImage')
        tex.image=bpy.data.images.load(str(src/m[key]),check_existing=False)
        tex.image.colorspace_settings.name='sRGB' if key in ('texture','emissiveTexture') else 'Non-Color'
        return tex
    base=m['base']
    bs.inputs['Base Color'].default_value=base
    alpha=base[3]
    if 'texture' in m:
        t=texture('texture')
        color=tree.nodes.new('ShaderNodeMixRGB')
        color.blend_type='MULTIPLY'
        color.inputs[0].default_value=1
        color.inputs[1].default_value=base
        tree.links.new(t.outputs[0],color.inputs[2])
        tree.links.new(color.outputs[0],bs.inputs['Base Color'])
        alpha=mathnode(tree,'MULTIPLY',alpha,t.outputs[1])
    if m.get('blend'):connect(tree,bs.inputs['Alpha'],alpha)
    if m['cutoff']>=0:raise ValueError('unsupported cutoff')
    if 'mrTexture' in m:
        split=tree.nodes.new('ShaderNodeSeparateXYZ')
        tree.links.new(texture('mrTexture').outputs[0],split.inputs[0])
    for j,k in enumerate(('roughness','metallic'),1):
        value=m[k]
        if 'mrTexture' in m:value=mathnode(tree,'MULTIPLY',value,split.outputs[j])
        connect(tree,bs.inputs[k.title()],value)
    if 'normal' in m:
        nm=tree.nodes.new('ShaderNodeNormalMap')
        nm.inputs['Strength'].default_value=m['normalScale']
        tree.links.new(texture('normal').outputs[0],nm.inputs['Color'])
        tree.links.new(nm.outputs[0],bs.inputs['Normal'])
    if any(m['emissive']):raise ValueError('unexpected emitter')
    if m.get('unlit'):
        # Keep authored unlit color on primary hits only. No invented emitters.
        if 'texture' in m:raise ValueError('unexpected textured unlit')
        eye=tree.nodes.new('ShaderNodeLightPath')
        bs.inputs['Base Color'].default_value=(0,0,0,1)
        bs.inputs['Emission Color'].default_value=base
        tree.links.new(eye.outputs['Is Camera Ray'],bs.inputs['Emission Strength'])
    return mat

mats=[material(m) for m in s['materials']]
cache={}
draws=[]
for d in s['draws']:
    j=d['material']
    key=d['first'],d['count'],j
    if key not in cache:
        ids,inv=np.unique(ix[d['first']:d['first']+d['count']],return_inverse=True)
        vv=v[ids]
        tri=inv.reshape(-1,3)
        mesh=bpy.data.meshes.new('mesh')
        mesh.from_pydata(vv[:,:3].tolist(),[],tri.tolist())
        mesh.update()
        uv=vv[inv,6:].copy()
        if t:=s['materials'][j].get('triplanar'):
            axis=np.repeat(np.argmax(abs(vv[tri,3:6].mean(1)),axis=1),3)
            x,y,z=(vv[inv,:3]*t['scale']+t['offset']).T
            uv[:,0]=np.where(axis==0,-z,x)
            uv[:,1]=np.where(axis==1,z,-y)
        uv[:,1]=1-uv[:,1]
        mesh.uv_layers.new().data.foreach_set('uv',uv.ravel())
        mesh.polygons.foreach_set('use_smooth',np.ones(len(tri),bool))
        mesh.normals_split_custom_set_from_vertices(vv[:,3:6].tolist())
        mesh.materials.append(mats[j])
        cache[key]=mesh,ids
    mesh,ids=cache[key]
    draws.append((obj('draw',mesh),d,ids))

def update(f):
    if f['ortho'] or any(f['ambient']+f['background']) or f['fog']['height_density']:
        raise ValueError('unsupported camera, sky or fog')
    mist.inputs[1].default_value=-f['fog']['density']
    mix.inputs[1].default_value=(*f['fog']['color'],1)
    for m,over in zip(s['materials'],f['material_overrides'],strict=True):
        if over and any(m[k]!=value for k,value in over.items()):raise ValueError('changing material')
    for o,d,ids in draws:
        j=d['object']
        T=f['transforms'][j]
        o.hide_render=T is None
        if not T:continue
        o.matrix_world=Matrix([*T,[0,0,0,1]])
        if 'skin_offset' not in d:continue
        data=w[d['skin_offset']+ids-d['vertex_start']]
        wt=data['w'].astype(float)
        total=wt.sum(1)
        palette=np.array(f['skin'][j])
        b=palette[np.where(wt>0,data['j'],0)]
        matrix=np.einsum('ni,nijk->njk',wt/np.where(total[:,None]>0,total[:,None],1),b)
        matrix[total==0]=np.eye(4)[:3]
        pos=np.einsum('nij,nj->ni',matrix[:,:,:3],v[ids,:3])+matrix[:,:,3]
        norm=np.einsum('nij,nj->ni',matrix[:,:,:3],v[ids,3:6])
        norm/=np.maximum(np.linalg.norm(norm,axis=1,keepdims=True),1e-20)
        o.data.vertices.foreach_set('co',pos.astype('f4').ravel())
        o.data.update()
        o.data.normals_split_custom_set_from_vertices(norm.tolist())
    F,R,U=map(Vector,(f['forward'],f['right'],f['up']))
    cam.matrix_world=Matrix((R.normalized(),U.normalized(),-F.normalized())).transposed().to_4x4()
    cam.location=f['eye']
    cam.data.lens=cam.data.sensor_width/(2*R.length)
    cam.data.clip_start=f['near']
    cam.data.clip_end=f['far']
    for lamp in list(bpy.data.lights):bpy.data.lights.remove(lamp,do_unlink=True)
    for l in f['lights']:
        light=bpy.data.lights.new('lamp','SPOT' if 'spot' in l else 'POINT')
        o=obj('lamp',light)
        o.location=l['position']
        light.shadow_soft_size=0
        light.energy=4*math.pi*max(l['power'])
        light.color=np.asarray(l['power'])/max(l['power'])
        if 'spot' in l:
            o.rotation_euler=Vector(l['spot']).to_track_quat('-Z','Y').to_euler()
            light.spot_size=2*math.radians(l['angle'])
            light.spot_blend=1
        if a.art:
            light.use_shadow=a.block or l['shadows'] or (a.spot_block and 'spot' in l)
            if a.spot_square and 'spot' in l:continue
            if a.point_square and 'spot' not in l:continue
            light.use_nodes=True
            tree=light.node_tree
            dist=tree.nodes.new('ShaderNodeLightPath').outputs['Ray Length']
            ratio=mathnode(tree,'DIVIDE',dist,l['range'])
            fall=mathnode(tree,'SUBTRACT',1,mathnode(tree,'POWER',ratio,4))
            gain=mathnode(tree,'POWER',mathnode(tree,'MAXIMUM',0,fall),2)
            gain=mathnode(tree,'MULTIPLY',gain,mathnode(tree,'POWER',dist,2-l['decay']))
            emission=tree.nodes.get('Emission')
            tree.links.new(gain,emission.inputs['Strength'])
    bpy.context.view_layer.update()

def shells(f):
    # Reference-only interpretation of the original backlit emitter geometry.
    # Require agreement from at least five of the six axial probes.
    from collections import Counter
    material_ids={o.name:d["material"] for o,d,ids in draws}
    for o,d,ids in draws:o.material_slots[0].link='DATA'
    bpy.context.view_layer.update()
    deps=bpy.context.evaluated_depsgraph_get()
    assigned=set()
    lamps=[o for o in sc.objects if o.type=='LIGHT']
    for l in f['lights']:
        if 'spot' in l:continue
        centre=Vector(l['position'])
        hits=[]
        for axis in np.r_[np.eye(3),-np.eye(3)]:
            ok,_,_,_,o,_=sc.ray_cast(deps,centre,Vector(axis),distance=.2)
            if ok:hits.append(o)
        bulb,n=Counter(hits).most_common(1)[0]
        if n<5 or bulb.name in assigned:raise ValueError('review bulb association')
        assigned.add(bulb.name)
        if a.open_bulb:
            bulb.visible_shadow=False
            continue
        light=min(lamps,key=lambda o:(o.location-centre).length)
        if (light.location-centre).length>.00001:raise ValueError('wrong lamp')
        light.hide_render=True
        mesh=bulb.data
        coords=np.array([tuple(bulb.matrix_world@pt.co-centre) for pt in mesh.vertices])
        tri=coords[np.array([tuple(face.vertices) for face in mesh.polygons])]
        n=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
        area=np.linalg.norm(n,axis=1).sum()/2
        if np.median((n*tri[:,0]).sum(1))<=0:raise ValueError('inward shell')
        mat=mats[material_ids[bulb.name]].copy()
        tree=mat.node_tree
        bs=tree.nodes['Principled BSDF']
        bs.inputs['Emission Color'].default_value=(*np.array(l['power'])*4/area,1)
        front=mathnode(tree,'SUBTRACT',1,tree.nodes.new('ShaderNodeNewGeometry').outputs['Backfacing'])
        tree.links.new(front,bs.inputs['Emission Strength'])
        bulb.material_slots[0].link='OBJECT'
        bulb.material_slots[0].material=mat

    bpy.context.view_layer.update()

for i in (() if a.prepare_only else a.frames):
    f=json.loads((a.capture/f'{i:04}.json').read_text())
    if a.crops:
        x,y=(200,360) if i==145 else (1660,1170)
        if a.loss:x,y=2700,900
        r.use_border=r.use_crop_to_border=True
        r.border_min_x=(x+.1)/3840
        r.border_max_x=(x+480+.1)/3840
        r.border_min_y=(2160-y-270+.1)/2160
        r.border_max_y=(2160-y+.1)/2160
    update(f)
    if a.shell or a.open_bulb:shells(f)
    for seed in a.seeds:
        c.seed=seed
        bpy.ops.render.render()
        file=a.out/'frame.exr'
        bpy.data.images['Render Result'].save_render(str(file.resolve()),scene=sc)
        image=bpy.data.images.load(str(file.resolve()),check_existing=False)
        x=np.empty((image.size[1],image.size[0],4),np.float32)
        image.pixels.foreach_get(x.ravel())
        bpy.data.images.remove(image)
        if not np.isfinite(x).all() or x.max()<=0:raise ValueError('invalid reference')
        np.save(a.out/f'{i}-{seed}.npy',x[::-1,:,:3].astype('f2'))
        file.unlink()
        print("Reference",i,seed,x.shape[:2],flush=True)
