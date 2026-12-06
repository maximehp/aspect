"""Called by gloss.py in Blender. Preserve first-bounce geometry and direct highlights."""
import json, runpy, subprocess, sys, time
from pathlib import Path
import bpy
import numpy as np
from mathutils import Vector

# Use the same Pillow installation as the capture driver, even when its
# virtual environment is outside Blender's search path.
work,python=sys.argv[sys.argv.index('--')+1:]
root=Path(work)
game=Path(__file__).resolve().parents[1]/'adapters/games'
sys.argv=['blender','--',str(root/'audit'),str(root),'--prepare-only','--shell','--samples','256']
g=runpy.run_path(str(game/'physical.py'))
r,sc,c=g['r'],g['sc'],g['c']
op,connect=g['mathnode'],g['connect']
gates=[]
layer=sc.view_layers[0]
layer.aovs.add().name='GlossCoverage'
for obj,d,_ in g['draws']:
    obj.pass_index=int('skin_offset' in d)


def instrument(mat):
    tree=mat.node_tree
    add=tree.nodes.new
    path=add('ShaderNodeLightPath').outputs
    p=add('ShaderNodeNewGeometry').outputs['Position']
    first=op(tree,'COMPARE',path['Ray Depth'],1)
    first.node.inputs[2].default_value=.01
    mask=op(tree,'MULTIPLY',path['Is Glossy Ray'],first)
    rough=tree.nodes['Principled BSDF'].inputs['Roughness']
    channels=add('ShaderNodeCombineXYZ')
    connect(tree,channels.inputs[0],rough.links[0].from_socket if rough.is_linked else rough.default_value)
    channels.inputs[1].default_value=1
    metal=tree.nodes['Principled BSDF'].inputs['Metallic']
    connect(tree,channels.inputs[2],metal.links[0].from_socket if metal.is_linked else metal.default_value)
    aov=add('ShaderNodeOutputAOV')
    aov.aov_name='GlossCoverage'
    tree.links.new(channels.outputs[0],aov.inputs['Color'])
    outside=0
    planes=[]
    for _ in range(4):
        dot=add('ShaderNodeVectorMath')
        dot.operation='DOT_PRODUCT'
        connect(tree,dot.inputs[0],p)
        test=op(tree,'LESS_THAN',dot.outputs['Value'],0)
        planes.append((dot.inputs[1],test.node.inputs[1]))
        outside=op(tree,'MAXIMUM',outside,test)
    power=add('ShaderNodeValue').outputs[0]
    all_hits=add('ShaderNodeValue').outputs[0]
    skin=add('ShaderNodeValue').outputs[0]
    moving=op(tree,'MULTIPLY',skin,add('ShaderNodeObjectInfo').outputs['Object Index'])
    regular=op(tree,'MULTIPLY',power,op(tree,'MAXIMUM',outside,all_hits))
    factor=op(tree,'MULTIPLY',mask,op(tree,'MAXIMUM',regular,moving))
    black=add('ShaderNodeBsdfDiffuse')
    black.inputs[0].default_value=(0,0,0,1)
    dst=tree.nodes['Material Output'].inputs['Surface']
    mix=add('ShaderNodeMixShader')
    tree.links.new(factor,mix.inputs[0])
    tree.links.new(dst.links[0].from_socket,mix.inputs[1])
    tree.links.new(black.outputs[0],mix.inputs[2])
    tree.links.new(mix.outputs[0],dst)
    gates.append((power,all_hits,skin,planes))


# Keep blend, unlit and emissive shell contacts unchanged. Each shell gets
# a per-object material copy. Disconnect its gate before evaluating it.
for m,mat in zip(g['s']['materials'],g['mats']):
    if not (m.get('blend') or m.get('unlit')):
        instrument(mat)
print('MATERIALS',len(gates),len(g['mats']),flush=True)


def render(pose,mode,seed):
    F,R,U,E=map(Vector,(pose['forward'],pose['right'],pose['up'],pose['eye']))
    for power,all_hits,skin,planes in gates:
        power.default_value=float(mode in ('screen','none'))
        all_hits.default_value=float(mode=='none')
        skin.default_value=float(mode=='skin')
        for (normal,bias),edge in zip(planes,(R,-R,U,-U)):
            n=F.normalized()*edge.length+edge.normalized()
            normal.default_value=n
            bias.default_value=n.dot(E)
    # shells() copies base materials, including instrumentation. Keep
    # their direct emission and responses independent of every gate.
    for obj in sc.objects:
        if obj.type=='MESH' and obj.material_slots[0].link=='OBJECT':
            t=obj.material_slots[0].material.node_tree
            dst=t.nodes['Material Output'].inputs['Surface']
            mix=dst.links[0].from_node
            if mix.type=='MIX_SHADER':
                t.links.new(mix.inputs[1].links[0].from_socket,dst)
    c.seed=seed
    c.samples=1 if mode=='rough' else 256
    output=g['ct'].nodes['Composite'].inputs[0]
    source=g['rl'].outputs['GlossCoverage'] if mode=='rough' else g['mix'].outputs[0]
    g['ct'].links.new(source,output)
    start=time.monotonic()
    bpy.ops.render.render()
    elapsed=time.monotonic()-start
    file=root/'gloss.exr'
    bpy.data.images['Render Result'].save_render(str(file),scene=sc)
    im=bpy.data.images.load(str(file),check_existing=False)
    expected=(120,120) if r.use_border else (3840,2160)
    assert tuple(im.size)==expected,tuple(im.size)
    data=np.empty((*expected[::-1],4),np.float32)
    im.pixels.foreach_get(data.ravel())
    bpy.data.images.remove(im)
    file.unlink()
    assert np.isfinite(data).all()
    print('CROP',mode,seed,round(elapsed,3),flush=True)
    return data[::-1,:,:3].copy()


# Same display mapping as adapters/games/physical_score.py.
def fit(x):
    return (x*(x+.0245786)-.000090537)/(x*(.983729*x+.432951)+.238081)


def display(x,m):
    assert m['mode']==3 and m['contrast']==m['saturation']==1
    first=np.array([[.59719,.35458,.04823],[.076,.90834,.01566],[.0284,.13383,.83777]])
    second=np.array([[1.60475,-.53108,-.07367],[-.10208,1.10813,-.00605],[-.00327,-.07276,1.07602]])
    y=fit(np.maximum(x,0)*m['exposure']*1.8@first.T)@second.T
    v=(y*m['brightness']/fit(1.8*m['white'])).clip(0,1)
    return np.where(v>.0031308,1.055*v**(1/2.4)-.055,12.92*v)*255


def rms(x):return round(float(np.mean(x*x)**.5),4)


def score(pair):
    # Each value stacks frames, then independent seeds and their linear mean.
    full,limited,none=(np.stack([p[m] for p in pair]) for m in ('full','screen','none'))
    original,ssr,aspect=(np.stack([p[m] for p in pair]) for m in ('original','ssr','aspect'))
    def report(name,v):
        diff=v[1]-v[0]
        print('ERROR',name,'space/change',rms(v[:,2]),rms(diff[2]),
              'half split',rms((v[:,0]-v[:,1])/2),rms((diff[0]-diff[1])/2),flush=True)
    report('reference',full)
    for m,v in [('original',original),('ssr',ssr),('aspect',aspect)]:
        report(m,v[:,None]-full)
    report('outside',full-limited)
    report('skinned',full-np.stack([p['skin'] for p in pair]))
    report('all eligible',full-none)
    # Can a positive scalar restore physical return from the screen increment?
    # Give it an oracle physical foundation and fit on the first pose only.
    shift=ssr-original
    target=full-none
    weight=max(0,float(np.sum(shift[0]*target[0,2])/max(1e-20,np.sum(shift[0]**2))))
    print('GAIN',weight,'second zero/unit/fit',rms(target[1,2]),rms(target[1,2]-shift[1]),
          rms(target[1,2]-weight*shift[1]),flush=True)


def crop(mode,frame,x,y):
    code="""from PIL import Image
import sys
x,y=map(int,sys.argv[2:])
sys.stdout.buffer.write(Image.open(sys.argv[1]).convert('RGB').crop((x,y,x+120,y+120)).tobytes())"""
    raw=subprocess.check_output([python,'-B','-c',code,str(root/mode/f'{int(frame):04}.png'),str(x),str(y)])
    return np.frombuffer(raw,'u1').reshape(120,120,3).astype(float)


def evaluate(frame,x,y,f):
    r.use_border=r.use_crop_to_border=True
    r.border_min_x,r.border_max_x=(x+.1)/3840,min(1,(x+120+.1)/3840)
    r.border_min_y,r.border_max_y=(2160-y-120+.1)/2160,min(1,(2160-y+.1)/2160)
    result={m:crop(m,frame,x,y) for m in ('original','ssr','aspect')}
    coverage=render(f,'rough',2251)
    use=coverage[:,:,1]>.99
    print('ROUGH',use.mean(),np.quantile(coverage[:,:,0][use],[.1,.5,.9]) if use.any() else [],flush=True)
    for m in ('full','screen','none','skin'):
        a,b=[render(f,m,seed) for seed in (2251,2252)]
        result[m]=display(np.stack([a,b,(a+b)/2]),f['tonemap'])
    return result


pairs={}
for frame,site in json.loads((root/'tiles.json').read_text()).items():
    f=json.loads((root/'audit'/f'{int(frame):04}.json').read_text())
    g['update'](f)
    g['shells'](f)
    if not pairs:
        r.use_border=False
        info=render(f,'rough',2251)[120:]
        rough,ok,metal=info.transpose(2,0,1)
        weight=(ok>.99)*(rough>=.1)*(rough<=.6)*(.04+.96*metal)
        weight=weight.reshape(17,120,32,120).mean(axis=(1,3))
        iy,ix=np.unravel_index(weight.argmax(),weight.shape)
        print('WEIGHT',weight.max(),flush=True)
        other=[int(120*ix),int(120*(iy+1))]
        pairs={'ssr':(site,[])}
        if other!=site:pairs['material']=(other,[])
        else:print('Material and SSR selected the same site',flush=True)
    for label,((x,y),pair) in pairs.items():
        print('FRAME',frame,label,x,y,flush=True)
        pair.append(evaluate(frame,int(x),int(y),f))
        if len(pair)==2:
            score(pair)
    if len(pair)==2:pairs={}
