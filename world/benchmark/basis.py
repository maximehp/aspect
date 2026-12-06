"""Sensitivity to the normal-map basis on planar fixture charts."""
import argparse
from run import *
from report import frontier

def main():
    p=argparse.ArgumentParser()
    p.add_argument('phase',choices=['draw','score'])
    p.add_argument('scratch',type=Path)
    p.add_argument('world',choices=['fixture','jump'])
    p.add_argument('--out',type=Path)
    p.add_argument('--records',type=Path)
    a=p.parse_args()
    t=a.scratch.resolve()
    scene=t/a.world
    cache=t/(a.world+'-basis.npy')
    if a.phase=='draw':
        prepare(scene,0,cache,packet_basis=True)
        return
    if a.out is None or a.records is None: p.error('score needs --out and --records')
    d=load(a.records/(a.world+'.json'))
    cfg=d['config']
    exe=t/'build/world'
    need(cfg['build']==dict(source=files(exe.parent),binary=sha(exe)),'build')
    need(inputs(scene)==cfg['inputs'],'input drift')
    refs,m=checked(cache,cfg['inputs'],0)
    out=dict(manifest=m,noise=pair_rms((refs[1].astype('i2')-refs[2])*.5),scores={},curves={})
    a.out.mkdir(parents=True,exist_ok=True)
    targets=a.out/(a.world+'-basis.json')
    for k,flags in cfg['flags'].items():
        need(flags==MODES[k],'mode')
        print(a.world,k,flush=True)
        with tempfile.TemporaryDirectory() as tmp:
            images=invoke(exe,scene,k,2,0,Path(tmp)/'run',[0,1])
            c=np.stack(list(images.values()))
            q,_=measure(c,refs)
            q['same_store']=q['rgb']==d['quality'][k]['0']['rgb']
            if q['same_store']:
                del q['rgb']
            out['scores'][k]=q
            if k=='combined':
                for i,(_,x,y) in enumerate(q['worst']):
                    if i and [x,y]==q['worst'][0][1:]: continue
                    panel(a.out/f'{a.world}-basis-{i}.png',c,refs[0],(x,y))
    for stage in ('rates','repeat','AC-reverse'):
        times=d['rates'] if stage=='rates' else dict(d['repeat'])
        if stage=='AC-reverse':
            times.update(d.get('power_check',{}))
            from power import on_ac
            if not all(on_ac(row) for row in times.values()): continue
        for draw in ('mean','A','B'):
            points=[(k,times[k]['mean'],q['rms'] if draw=='mean' else q['draws'][int(draw=='B')])
                    for k,q in out['scores'].items() if q['same_store']]
            out['curves'][stage+'-'+draw]=frontier(points)
    put(targets,out)
if __name__=='__main__':
    main()
