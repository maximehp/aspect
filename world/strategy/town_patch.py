"""Native Cycles path ablation at an identified failure. No camera or material remap."""
import os, shutil, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
import town

setup = """
r.use_border=True
r.border_min_x,r.border_max_x=2758/3840,2882/3840
r.border_min_y,r.border_max_y=358/2160,482/2160
r.use_crop_to_border=False
c.max_bounces=LIMIT
if BLACK:
    assert s['materials'][0]['name']=='GrassMaterial'
    tree=mats[0].node_tree
    n=tree.nodes
    output=n['Material Output'].inputs[0]
    previous=output.links[0].from_socket
    mix=n.new('ShaderNodeMixShader')
    tree.links.new(n.new('ShaderNodeLightPath').outputs['Is Camera Ray'],mix.inputs[0])
    dark=n.new('ShaderNodeEmission')
    dark.inputs[0].default_value=(0,0,0,1)
    tree.links.new(dark.outputs[0],mix.inputs[1])
    tree.links.new(previous,mix.inputs[2])
    tree.links.new(mix.outputs[0],output)
"""

def rms(x):
    return float(np.mean(x.astype('d')**2)**.5)

def patch(t):
    ref=town.common.ref
    crop=np.s_[1680:1800,2760:2880]
    out={}
    for key,limit,black in [('direct',0,False),('one',1,False),('full',6,False),('noGrassReturn',6,True)]:
        src=ref.adapter()
        target='for i in a.indices:\n'
        assert src.count(target)==1
        p=t/f'{key}.py'
        p.write_text(src.replace(target,setup.replace('LIMIT',str(limit)).replace('BLACK',str(black))+target))
        d=t/key
        cmd=[os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),
             '-b','--factory-startup','-t','1','--python-exit-code','1','-P',p,'--',town.scene,d,
             '--indices','31','--cpu','--samples','64','--seeds','2031','2032']
        with tempfile.TemporaryFile(mode='w+t') as log:
            if subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT).returncode:
                log.seek(0)
                raise RuntimeError(log.read()[-2000:])
        a,b=[np.load(d/f'31-{i}.npy',mmap_mode='r')[crop].copy() for i in (2031,2032)]
        shutil.rmtree(d)  # created exclusively by the successful crop subprocess
        x=ref.display((a+b)*.5)
        out[key]=x
        print(key,x.mean((0,1)),rms((ref.display(a).astype(float)-ref.display(b))*.5),file=sys.stderr)
    for k,x in out.items():
        print(k,'vs full',rms(x.astype(float)-out['full']),file=sys.stderr)
    return out

def compare(t,out):
    import town_review
    for k in town.order:
        x=town_review.image(t,k,31)[1680:1800,2760:2880]
        print(k,x.mean((0,1)),{q:round(rms(x.astype(float)-v),3) for q,v in out.items()},file=sys.stderr)

if __name__=='__main__':
    sys.exit(town.scratch.managed(patch))
