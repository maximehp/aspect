"""Native two-draw reference. Cache only transient display codes between trials."""
from pathlib import Path
import json, os, subprocess, sys, tempfile, hashlib
import numpy as np
HERE = Path(__file__).resolve().parent
WORLD = HERE.parent
W = WORLD.parent/'benchmarks/aspect-world'
sys.dont_write_bytecode = True
sys.path.insert(0,str(W/'review'))
from inputs import sha, need
from score import display

def load(p):
    return json.loads(p.read_text())

def inputs(scene):
    s=load(scene/'scene.json')
    names={'scene.json','frames.json',s['vertices'],s['indices']}
    names.update(m[k] for m in s['materials'] for k in
                 ('texture','mrTexture','emissiveTexture','normal') if m.get(k))
    return {n:sha(scene/n) for n in sorted(names)}

def adapter(packet_basis=False):
    # Extend the frozen Blender import in memory. Fail closed on source drift.
    src=(W/'review/cycles.py').read_text()
    def sub(old,new):
        nonlocal src
        need(src.count(old)==1,old)
        src=src.replace(old,new)
    sub("'mrTexture','emissiveTexture'","'mrTexture','emissiveTexture','normal'")
    sub("key=(name,k=='mrTexture')","key=(name,k in ('mrTexture','normal'))")
    sub("    b=tex('texture')","""    bs.inputs['Transmission Weight'].default_value=m.get('transmission',0)
    bs.inputs['IOR'].default_value=m.get('ior',1.5)
    normal=tex('normal')
    if normal:
        tangent=n.new('ShaderNodeNormalMap')
        tangent.inputs['Strength'].default_value=m.get('normalScale',1)
        link(normal.outputs[0],tangent.inputs['Color'])
        link(tangent.outputs[0],bs.inputs['Normal'])
    b=tex('texture')""")
    sub("lights=[obj(k,bpy.data.lights.new(k,'POINT')) for k in ('key','fill')]",
        """def sources(f):
    return f['lights'] if 'lights' in f else [dict(position=f['light'+s],power=f['power'+s]) for s in ('','2')]
lights=[obj(str(k),bpy.data.lights.new(str(k),'POINT')) for k in range(max(len(sources(frames[i])) for i in a.indices))]""")
    sub("""    for l,suffix in zip(lights,['','2']):
        l.location=f['light'+suffix]
        power=f['power'+suffix]""","""    for l in lights: l.data.energy=0
    for l,source in zip(lights,sources(f)):
        l.location=source['position']
        power=source['power']""")
    if packet_basis:
        # Blender uses (u,1-v) to address the same texel. Its positive V basis
        # reverses on these planar charts, so negate the decoded Y coefficient.
        sub("        link(normal.outputs[0],tangent.inputs['Color'])", """        flip=n.new('ShaderNodeVectorMath')
        flip.operation='MULTIPLY_ADD'
        link(normal.outputs[0],flip.inputs[0])
        flip.inputs[1].default_value=(1,-1,1)
        flip.inputs[2].default_value=(0,1,0)
        link(flip.outputs[0],tangent.inputs['Color'])""")
    return src

def codes(root, i, hashes, script, spp):
    events=list(map(json.loads,(root/'events.jsonl').read_text().splitlines()))
    need(events[0]['inputs']==hashes and events[0]['script']==script,'reference operands')
    draws=[]
    for j in (i,i+1):
        samples=[]
        for seed in (2031,2032):
            q,=[r for r in events if r.get('frame')==j and r.get('seed')==seed]
            path=root/f'{j}-{seed}.npy'
            need(sha(path)==q['raw'] and q['spp']==spp,'reference draw')
            x=np.load(path,mmap_mode='r')
            need(x.shape==(2160,3840,3) and x.dtype==np.float32,'reference plane')
            samples.append(x)
        draws.append([display((samples[0]+samples[1])*.5),*map(display,samples)])
    return np.asarray(draws).transpose(1,0,2,3,4),events

def digest(x):
    return hashlib.sha256(np.ascontiguousarray(x)).hexdigest()

def prepare(scene,i,cache,spp=16,existing=None,packet_basis=False):
    hashes=inputs(scene)
    legacy=scene.resolve() in [(W/'assets'/w).resolve() for w in ('first','second')]
    src=(W/'review/cycles.py').read_text() if legacy else adapter(packet_basis)
    script=hashlib.sha256(src.encode()).hexdigest()
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)/'draws'
        if existing is None:
            py=Path(d)/'cycles.py'
            py.write_text(src)
            subprocess.run([os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),
                '-b','--factory-startup','--python-exit-code','1','-P',py,'--',scene.resolve(),root,
                '--indices',str(i),str(i+1),'--samples',str(spp)],check=True)
        else:
            root=existing
        x,events=codes(root,i,hashes,script,spp)
        write(cache,x,events,i)

def write(cache,x,events,i):
    cache.parent.mkdir(parents=True,exist_ok=True)
    manifest=dict(events=[e for e in events if 'frame' not in e or e['frame'] in (i,i+1)],
                  start=i,digest=digest(x))
    with cache.open('xb') as f:
        np.save(f,x)
    cache.with_suffix('.json').write_text(json.dumps(manifest)+'\n')

def checked(cache,hashes,i):
    m=load(cache.with_suffix('.json'))
    x=np.load(cache,mmap_mode='r')
    need(m['start']==i and m['events'][0]['inputs']==hashes,'wrong operands')
    need(x.shape==(3,2,2160,3840,3) and x.dtype==np.uint8 and digest(x)==m['digest'],'bad cache')
    return x,m
