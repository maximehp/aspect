"""Explicit spherical references. Older disk reproductions keep their defaults."""
import sys
sys.dont_write_bytecode=True
import os,subprocess
from pathlib import Path
import surviving_images,surviving_exit,finite,sphere_lights
from surviving import scratch,need,log

def prepare():
    exe=os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender')
    expr="""import bpy
p=bpy.data.lights.new('Calibration','POINT')
print('CALIBRATION',bpy.app.version,p.use_soft_falloff,p.normalize)
if bpy.app.version!=(4,5,2) or not p.use_soft_falloff or not p.normalize:raise RuntimeError('review Blender version and light defaults')
p.use_soft_falloff=False
if p.use_soft_falloff:raise RuntimeError('sphere switch failed')"""
    raw=subprocess.check_output([exe,'-b','--factory-startup','--python-exit-code','1','--python-expr',expr],text=True)
    log(next(x for x in raw.splitlines() if x.startswith('CALIBRATION')))
    ref=finite.common.ref;original=ref.adapter
    ref.adapter=lambda:sphere_lights.explicit(original())

def measure(d,a,poses,xy,frames):
    prepare()
    # Reuse the exact same captures. The changed-only subset is
    # exploratory and selection-dependent. Keep the fixed crop primary.
    from surviving_images import run,np
    original=finite.cycles;invoke=run.invoke;x,y=xy
    target={};images={}
    def grab(*args,**kw):
        out=original(*args,**kw);target.update(out);return out
    def read(*args,**kw):
        out=invoke(*args,**kw)
        images[args[2]]=np.stack([out[i][y:y+240,x:x+240] for i in range(2)]).astype(float)
        return out
    path=a.plate;a.plate=None
    finite.cycles=grab;run.invoke=read
    try:rows=surviving_images.measure(d,a,poses,xy,frames)
    finally:finite.cycles=original;run.invoke=invoke;a.plate=path
    ref=np.stack(list(target.values())).astype(float)
    base=images[a.images.split()[0]]
    rms=lambda v:round(float(np.mean(v*v)**.5),5)
    for k,v in images.items():
        take=(v!=base).any(3)
        if not take.any():continue
        old=base-ref[:,0];new=v-ref[:,0]
        jump=np.abs(new)-np.abs(old);i,b,c,g=np.unravel_index(jump.argmax(),jump.shape)
        z=rows[k];z.update(changedPrior=rms(old[take]),changedNew=rms(new[take]),
                           changedSplit=rms(.5*(ref[:,1]-ref[:,2])[take]),maxWorse=float(jump.max()),
                           maxBetter=float(-jump.min()),where=f'{i} {x+c} {y+b} {g}',
                           values=' '.join(str(int(t)) for t in [base[i,b,c,g],v[i,b,c,g],*ref[i,:,b,c,g]]))
    if path:
        from PIL import Image,ImageDraw
        title=dict(town='Truck Town',second='Country Kitchen')[a.scene]
        keys=list(images);sel=list(dict.fromkeys([*keys[:2],keys[-1]]))
        names=dict(H64='Previous World',jetarc='Curved moments',signed='Signed remainder')
        cols=[(names.get(k,k),images[k]) for k in sel]+[('Cycles · sphere',ref[:,0])]
        result=[]
        for i in range(2):
            im=Image.new('RGB',(256*len(cols),324),'#121926')
            p=ImageDraw.Draw(im);font=surviving_images.f.sf.font(16)
            p.text((8,8),f'{title}    ·    native 3840 × 2160 crop at ({x}, {y})    ·    state {i}',font=font)
            for j,(label,z) in enumerate(cols):
                p.text((8+256*j,32),label,font=font)
                im.paste(Image.fromarray(z[i].astype('u1')),(8+256*j,56))
            p.text((8,300),'Native pixels    ·    two states, 0.8 seconds each    ·    Cycles reference averages 512 paths per pixel',font=font)
            result.append(im)
        with path.open('xb') as stream:
            result[0].save(stream,format='PNG',save_all=True,append_images=result[1:],duration=800,loop=0)
    return rows

if __name__=='__main__':
    # The only change to the previous exit control is the reference lamp.
    prepare()
    sys.exit(scratch.managed(surviving_exit.main))
