"""Native joint endpoint study. See JOINT_OPT.md. All generated source is disposable."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import argparse,shutil
import lowray as l
from lowray import M,run,need,here,scratch
p=l.s.p
# discovery direction, any hit, projected fit, empirical shrinkage
variants=dict(a=(0,1,0,0),b=(0,0,0,0),e=(1,0,0,0),f=(2,0,0,0),
              r=(0,0,1,0),s=(1,0,1,0),t=(2,0,1,0),
              u=(0,0,1,.85),v=(1,0,1,.85),w=(2,0,1,.85))
edges=dict(c=(0,1,0,1),d=(0,0,1,1),g=(1,0,1,1),h=(2,0,1,1),i=(2,0,1,0),j=(2,0,0,1))
dual=dict(k=(0,0,1,0),m=(1,0,1,0),n=(2,0,1,0),o=(1,0,0,0),q=(2,0,0,0))
edges.update(dual);variants.update(edges)
pool=dict(l=(0,1,0,.90),p=(0,0,0,.90),x=(1,0,0,.90),y=(2,0,0,.90),z=(2,1,0,.90))
variants.update(pool)
def exe(d,k):return d/('joint'+k[0])/'world' if k[0] in variants else l.exe(d,k)
def patch(e,k):
    l.patch(e,'U')
    M.edit(e,'beams.metal','    device const HitBatch *b;','    device const HitBatch *b; uint jointPixel,jointLane;')
    M.edit(e,'world.metal','uint2 xy [[thread_position_in_grid]]){','uint2 xy [[thread_position_in_grid]],uint lane [[thread_index_in_simdgroup]]){')
    M.edit(e,'world.metal','    ExecPoint v=points[id];','    g.jointPixel=id;g.jointLane=lane;ExecPoint v=points[id];')
    M.edit(e,'finite.metal','value=conventionalSource(scene,g,masked,a,seed);','value=jointResponse(scene,g,a,light);')
    src=e/'source_controls.metal'
    tags=''.join(f'#define JO_{x} {v}\n' for x,v in zip(('DIR','ANY','FIT','SHRINK'),variants[k]))
    src.write_text(src.read_text().split('inline float3 conventionalSource')[0]+tags+(here/'jointopt.metal').read_text())
    if k in pool:
        x=src.read_text().replace('inline float3 jointResponse(',f'#define JO_MOVE {int(k!="l")}\n'+(here/'jointopt_transfer.metal').read_text()+'\ninline float3 jointResponse(')
        src.write_text(x.split('    float3 value=o.sum/EMITTER_COUNT;\n#if JO_FIT')[0]+'    return jointPool(a,o);\n}\n')
    if k in edges:
        M.edit(e,'finite.metal','value=jointResponse(','value=jointEdges(')
        src.write_text(src.read_text().split('struct JointLaw')[0]+'#define JO_EXCHANGE '+str(variants[k][3])+'\n'+(here/'jointopt_edge.metal').read_text())
        if k in dual:
            M.edit(e,'finite.metal','value=jointEdges(','value=jointDual(')
            src.write_text(src.read_text().split('inline float3 jointEdges')[0]+'#define JO_SURFACE '+str(variants[k][0])+'\n'+(here/'jointopt_dual.metal').read_text())
    l.s.pa.build(e)
def prepare(d,a,keys):
    controls=[k for k in keys if k[0] not in variants]
    track,xy=l.prepare(d,a,controls)
    for v in dict.fromkeys(k[0] for k in keys if k[0] in variants):
        e=d/('joint'+v);shutil.copytree(d/'engine',e);patch(e,v)
    for k in keys:
        if k[0] in variants:run.MODES[k]=l.flags('U'+k[1:])+' --emitter-method 1'
    p.exe=exe
    return track,xy
def main(d):
    t=argparse.ArgumentParser(description=__doc__)
    t.add_argument('scene',choices=('chess','first','town','second','sponza'))
    t.add_argument('--packet',type=Path);t.add_argument('--modes',required=True)
    t.add_argument('--frames',type=int,default=4);t.add_argument('--orders',type=int,choices=[1,2],default=2)
    t.add_argument('--images',action='store_true')
    t.add_argument('--screen',action='store_true')
    t.add_argument('--show',default='a1 t1 w1')
    t.add_argument('--table',type=Path);t.add_argument('--plate',type=Path)
    a=t.parse_args();a.radius=1;a.secondary=False
    scene=a.scene
    if scene=='chess':
        import jointopt_scene
        if not a.packet:a.packet=d/'chess';jointopt_scene.acquire(a.packet)
        a.scene='sponza'
    keys=a.modes.split();track,xy=prepare(d,a,keys)
    if a.images or a.screen:
        import jointopt_images
        return jointopt_images.compare(d,a,xy,keys,scene)
    if a.plate:
        k=keys[0];need(len(keys)==1 and not a.plate.exists(),'one fresh native output')
        src=run.invoke(exe(d,k),d/'sphere',k,1,0,d/'image',[0],frames=d/'track.json',paths_only=True)
        shutil.copyfile(src[0],a.plate);return
    rows={k:dict(scene=scene,build=l.s.comparison.fingerprint(run.files(exe(d,k).parent))) for k in keys}
    receipt={};p.p.verify_receipts(receipt)
    p.timing(d,a,keys,track,rows,receipt)
if __name__=='__main__':raise SystemExit(scratch.managed(main))
