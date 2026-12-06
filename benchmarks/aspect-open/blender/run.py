"""Offline native comparator for Blender 4.5. Uses only Blender's bundled modules."""
import time
entered = time.perf_counter()
import argparse, hashlib, json, math, os, resource, sys, tempfile
from pathlib import Path
import bpy
import numpy as np
from mathutils import Matrix, Vector

clock = time.perf_counter
launch = float(os.environ.get('ASPECT_START', entered))
p = argparse.ArgumentParser()
p.add_argument('--input', type=Path, required=True)
p.add_argument('--output', type=Path, required=True)
p.add_argument('--engine', choices=['cycles','eevee'], required=True)
p.add_argument('--frames', default='0,1')
p.add_argument('--samples', type=int, default=1)
p.add_argument('--capture', action='store_true')
p.add_argument('--pilot', action='store_true')
p.add_argument('--calibrate', action='store_true')
a = p.parse_args(sys.argv[sys.argv.index('--')+1:])
ids = [int(i) for i in a.frames.split(',')]
if min(ids)<0 or len(set(ids))!=len(ids) or a.samples<1:
    raise ValueError('distinct nonnegative frames and positive sample count required')
a.output.mkdir(parents=True, exist_ok=False)
log = (a.output/'run.jsonl').open('x')
def record(event, **data):
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    line=json.dumps(dict(event=event, peakRSS=rss if sys.platform=='darwin' else rss*1024,
                         **data), allow_nan=False)
    print(line, file=log, flush=True)
    print(line, flush=True)

def obj(name, data):
    ob = bpy.data.objects.new(name,data)
    scene.collection.objects.link(ob)
    return ob

def node(t, **kw):
    n = tree.nodes.new('ShaderNode'+t)
    for k,v in kw.items(): setattr(n,k,v)
    return n

def wire(sock,x):
    if isinstance(x,bpy.types.NodeSocket): tree.links.new(x,sock)
    else: sock.default_value=x

def op(kind,*args):
    n=node('Math',operation=kind)
    for sock,x in zip(n.inputs,args): wire(sock,x)
    return n.outputs[0]

def material(name,kind):
    global tree
    m=bpy.data.materials.new(name)
    m.use_nodes=True
    tree=m.node_tree
    tree.nodes.clear()
    bs=node(kind)
    wire(node('OutputMaterial').inputs[0],bs.outputs[0])
    return m,bs

def lattice():
    # Signed lattice [-1024,1023]. RGBA float avoids colour conversion.
    i=np.arange(-1024,1024,dtype=np.int32).view(np.uint32)
    h=(i*1597334677)^((i*3812015801)[:,None])
    h=(h^(h>>16))*2246822519
    v=(h^(h>>13)).astype(np.float32)*2**-32
    img=bpy.data.images.new('lattice',2048,2048,float_buffer=True)
    img.colorspace_settings.name='Non-Color'
    pixels=np.ones((2048,2048,4),np.float32)
    pixels[:,:,:3]=v[:,:,None]
    img.pixels.foreach_set(pixels.ravel())
    img.update()
    return img

def finish():
    img=lattice()
    add=lambda x,y:op('ADD',x,y)
    mul=lambda x,y:op('MULTIPLY',x,y)
    mad=lambda x,y,z:op('MULTIPLY_ADD',x,y,z)
    floor=lambda x:op('FLOOR',x)
    def coord(x,smooth):
        f=op('FRACT',x)
        q=add(floor(x),mul(mul(f,f),mad(-2,f,3))) if smooth else floor(x)
        return mad(q,1/2048,1024.5/2048)
    def noise(x,y,smooth=True):
        xy=node('CombineXYZ')
        for s,t in zip(xy.inputs,(x,y)): wire(s,coord(t,smooth))
        tex=node('TexImage',image=img,interpolation='Linear',extension='EXTEND')
        wire(tex.inputs[0],xy.outputs[0])
        return node_scalar(tex.outputs[0])
    def node_scalar(c):
        n=node('SeparateXYZ')
        wire(n.inputs[0],c)
        return n.outputs[0]
    m,bs=material('finish','BsdfDiffuse')
    uv=node('SeparateXYZ')
    wire(uv.inputs[0],node('UVMap',uv_map='chart').outputs[0])
    x,y=uv.outputs[:2]
    g=noise(mul(3,x),mul(3,y))
    f=mad(.06,noise(mul(63,x),mul(63,y)),mad(.08,noise(mul(23,x),mul(23,y)),mad(.14,g,.84)))
    v=mul(add(y,.117),1/.54)
    u=add(mul(add(x,.23),1/1.08),op('FRACT',mul(.5,floor(v))))
    def edge(q,size): return mul(size,op('ABSOLUTE',op('SUBTRACT',q,op('ROUND',q))))
    d=op('MINIMUM',edge(u,1.08),edge(v,.54))
    stone=mul(mad(.08,noise(mul(5,x),mad(58,y,mul(4,g))),mad(.17,noise(u,v,False),.84)),
              mad(.52,op('MINIMUM',1,mul(d,1/.012)),.48))
    attr=node('Attribute',attribute_name='coat')
    factor=mul(f,mad(attr.outputs['Alpha'],add(stone,-1),1))
    scale=node('VectorMath',operation='SCALE')
    wire(scale.inputs[0],attr.outputs['Color'])
    wire(scale.inputs['Scale'],factor)
    cap=node('VectorMath',operation='MINIMUM')
    wire(cap.inputs[0],scale.outputs[0]); wire(cap.inputs[1],(.99,)*3)
    wire(bs.inputs[0],cap.outputs[0])
    return m

def setup():
    global scene,cam,mat,water,ball,metal
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene=bpy.context.scene
    r=scene.render
    r.resolution_x,r.resolution_y=(64,64) if a.calibrate else (3840,2160)
    r.resolution_percentage=100
    r.image_settings.file_format='OPEN_EXR'
    r.image_settings.color_depth='32'
    r.image_settings.color_mode='RGBA'
    r.use_compositing=False
    r.use_sequencer=False
    scene.world=bpy.data.worlds.new('black')
    scene.world.color=(0,0,0)
    devices=[]
    if a.engine=='cycles':
        r.engine='CYCLES'
        pref=bpy.context.preferences.addons['cycles'].preferences
        pref.compute_device_type='METAL'
        pref.refresh_devices()
        for d in pref.devices:
            d.use=d.type=='METAL'
            if d.use: devices.append(d.name)
        if not devices: raise RuntimeError('Metal device unavailable')
        c=scene.cycles
        c.device='GPU'
        c.samples=a.samples
        c.seed=0
        c.use_animated_seed=False
        c.use_adaptive_sampling=False
        c.use_denoising=False
        c.pixel_filter_type='BOX'
        c.max_bounces=c.diffuse_bounces=c.glossy_bounces=8
        c.sample_clamp_indirect=0
        c.blur_glossy=0
        c.caustics_reflective=True
        r.use_persistent_data=True
    else:
        r.engine='BLENDER_EEVEE_NEXT'
        e=scene.eevee
        e.taa_render_samples=a.samples
        if not a.pilot: e.shadow_pool_size='1024'
        e.use_raytracing=True
        e.ray_tracing_method='SCREEN'
        e.ray_tracing_options.resolution_scale='1'
        e.ray_tracing_options.use_denoise=False
        r.filter_size=1
    record('device',devices=devices,engine=r.engine)
    cam=obj('eye',bpy.data.cameras.new('eye'))
    scene.camera=cam
    cam.data.sensor_fit='HORIZONTAL'
    cam.data.clip_start=.001
    if a.calibrate: return
    mat=finish()
    water,w=material('water','BsdfAnisotropic')
    w.inputs['Roughness'].default_value=0
    fr=node('Fresnel')
    fr.inputs['IOR'].default_value=1.333
    wire(w.inputs[0],fr.outputs[0])
    metal,b=material('bronze','BsdfPrincipled')
    b.inputs['Metallic'].default_value=1
    b.inputs['Roughness'].default_value=.09
    bpy.ops.mesh.primitive_uv_sphere_add(segments=256,ring_count=128)
    ball=bpy.context.object
    ball.data.polygons.foreach_set('use_smooth',np.ones(len(ball.data.polygons),bool))
    ball.data.materials.append(metal)

def light(row):
    x,y,z,w,*rgb,h=row
    l=bpy.data.lights.new('panel','AREA')
    l.shape='RECTANGLE'
    l.size,l.size_y=2*w,2*h
    l.normalize=True
    peak=max(rgb)
    l.color=tuple(c/(peak or 1) for c in rgb)
    l.energy=math.pi*4*w*h*peak
    l.use_shadow_jitter=True
    ob=obj('panel',l)
    ob.location=(x,y,z)
    ob.rotation_euler.x=-math.pi/2

def build(doc,i):
    for ob in list(scene.objects):
        if ob in (cam,ball): continue
        ob_type=ob.type
        data=ob.data
        bpy.data.objects.remove(ob,do_unlink=True)
        if ob_type=='LIGHT': bpy.data.lights.remove(data)
        elif ob_type=='LIGHT_PROBE': bpy.data.lightprobes.remove(data)
        else: bpy.data.meshes.remove(data)
    f=doc['frames'][i]
    packet=([doc]+doc.get('replacements',[]))[f['packet']]
    basis=f['basis']
    if (basis[3],basis[7])!=(3840,2160): raise ValueError('native basis required')
    eye,forward,right,up=[Vector(basis[j:j+3]) for j in range(0,16,4)]
    axes=Matrix((right.normalized(),up.normalized(),-forward)).transposed()
    if abs(axes.determinant()-1)>1e-5 or abs(right.length/up.length-16/9)>1e-5:
        raise ValueError('unsupported camera')
    cam.matrix_world=axes.to_4x4()
    cam.location=eye
    cam.data.lens=cam.data.sensor_width/(2*right.length)
    rows=[[v+sum(t*d[j][k] for t,d in zip(f['edit'],packet['delta'],strict=True))
           for k,v in enumerate(row)] for j,row in enumerate(packet['rows'])]
    sphere=rows[0]
    ball.location=sphere[:3]
    ball.scale=(sphere[3],)*3
    metal.node_tree.nodes.get('Principled BSDF').inputs[0].default_value=(*sphere[4:7],1)
    first=1+packet['panels']
    for row in rows[1:first]: light(row)
    verts=[]; faces=[]; coords=[]; colors=[]; mirrors=[]
    for k,u,v,h,x,y,X,Y,r,g,b,t in rows[first:]:
        faces.append(tuple(range(len(verts),len(verts)+4)))
        mirrors.append(int(t<0))
        if t<0 and a.engine=='eevee' and not a.pilot:
            probe=bpy.data.lightprobes.new('reflection','PLANE')
            probe.clip_start=.002
            plane=obj('reflection',probe)
            origin=[0.]*3
            origin[int(k)],origin[int(u)],origin[int(v)]=h,(x+X)/2,(y+Y)/2
            plane.location=origin
            normal=[0.]*3
            normal[int(k)]=1 if eye[int(k)]>=h else -1
            plane.rotation_euler=Vector(normal).to_track_quat('Z','Y').to_euler()
            plane.scale=(max(X-x,Y-y),)*3
        corners=[(x,y),(X,y),(X,Y),(x,Y)]
        if k==1: corners.reverse()
        for q,z in corners:
            p=[0.]*3
            p[int(k)],p[int(u)],p[int(v)]=h,q,z
            verts.append(p)
            coords.append((q+.31*h,z-.17*h))
            colors.append((r,g,b,float(t>0)))
    if np.abs(coords).max()>16: raise ValueError('extend hash lattice')
    mesh=bpy.data.meshes.new('sheets')
    mesh.from_pydata(verts,[],faces)
    mesh.materials.append(mat); mesh.materials.append(water)
    mesh.polygons.foreach_set('material_index',np.array(mirrors,np.int32))
    mesh.uv_layers.new(name='chart').data.foreach_set('uv',np.asarray(coords,np.float32).ravel())
    mesh.color_attributes.new(name='coat',type='FLOAT_COLOR',domain='CORNER').data.foreach_set(
        'color',np.asarray(colors,np.float32).ravel())
    mesh.update()
    obj('sheets',mesh)
    return dict(packet=f['packet'],kind=f['kind'],basis=basis,edit=f['edit'],sheets=len(faces),panels=first-1)

def calibration():
    cam.location=(0,1,0)
    cam.rotation_euler.x=-math.pi/2
    cam.data.lens=1000
    bpy.ops.mesh.primitive_plane_add(size=4,rotation=(-math.pi/2,0,0))
    m,b=material('white','BsdfDiffuse')
    b.inputs[0].default_value=(1,1,1,1)
    bpy.context.object.data.materials.append(m)
    light([0,2,0,1,1,1,1,1])
    return {}

def save(i):
    with tempfile.TemporaryDirectory() as tmp:
        path=str(Path(tmp)/'linear.exr')
        bpy.data.images['Render Result'].save_render(path,scene=scene)
        img=bpy.data.images.load(path,check_existing=False)
        w,h=img.size
        if (w,h)!=(scene.render.resolution_x,scene.render.resolution_y): raise ValueError('size')
        px=np.empty(w*h*4,np.float32)
        img.pixels.foreach_get(px)
        bpy.data.images.remove(img)
    rgb=np.ascontiguousarray(px.reshape(h,w,4)[::-1,:,:3],dtype='<f4')
    if not np.isfinite(rgb).all() or rgb.max()<=0: raise ValueError('invalid capture')
    x=(1.65*np.maximum(rgb,0))**1.24
    out=np.full((h,w,4),255,np.uint8)
    out[:,:,:3]=np.rint(255*((x/(.74+x))**(1/2.2)).astype(np.float16).astype(np.float32)[:,:,::-1])
    hashes={}
    for ext,data in [('rgb',rgb),('bgra',out)]:
        data.tofile(a.output/f'{i}.{ext}')
        hashes[ext]=hashlib.sha256(data).hexdigest()
    return dict(hashes=hashes,mean=rgb.mean(axis=(0,1),dtype=float).tolist(),maximum=float(rgb.max()),
                negative=int((rgb<0).sum()),width=w,height=h)

raw=a.input.read_bytes()
doc=json.loads(raw)
record('config',pilot=a.pilot,source=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),engine=a.engine,samples=a.samples,frames=ids,capture=a.capture,calibrate=a.calibrate,
       version=bpy.app.version_string,build=bpy.app.build_hash.decode(),platform=sys.platform,
       sha256=hashlib.sha256(raw).hexdigest(),scriptEntry=entered-launch,queueDepth=1)
setup()
record('setup',elapsed=clock()-launch)
first=clock()
for i in ids:
    start=clock()
    state=calibration() if a.calibrate else build(doc,i)
    bpy.context.view_layer.update()
    submit=clock()
    if bpy.ops.render.render()!= {'FINISHED'}: raise RuntimeError('render failed')
    done=clock()
    record('frame',index=i,start=start-launch,submit=submit-launch,done=done-launch,
           prepMs=1000*(submit-start),renderMs=1000*(done-submit),latencyMs=1000*(done-start),**state)
    if a.capture:
        result=save(i)
        record('capture',index=i,captureMs=1000*(clock()-done),**result)
record('summary',completed=len(ids),seconds=done-first,startupToLast=done-launch,
       fps=None if a.capture else len(ids)/(done-first))
