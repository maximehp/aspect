"""Draw once per scene and score multiple players on the same two native pairs."""
import argparse, hashlib, json, os, random, subprocess, sys, tempfile
from pathlib import Path
sys.dont_write_bytecode=True
import reference as ref
import comparison, run
from run import np, measure, pair_rms, panel, rgb, tile, read

PAIRS=(0,31)

def poses(frames,order):
    if order=='mixed':
        return [frames[(137*(i//4)+i%4)%len(frames)] for i in range(48)]
    rng=random.Random(217)
    groups=[rng.sample(range(len(frames)),len(frames)) for _ in range(4)]
    result=[]
    for camera,lights,tint,objects in zip(*groups):
        f=dict(frames[camera])
        for key in ('light','light2','power','power2','lights','ambient'):
            if key in f: f[key]=frames[lights][key]
        f.update(tint=frames[tint]['tint'],offsets=frames[objects]['offsets'])
        result.append(f)
    return result

def clock(scene,cache,a):
    """Rebuild once and time fresh processes, using the external input identity."""
    hashes=ref.inputs(scene)
    comparison_scene=scene
    if a.expanded:
        sys.path.insert(0,str(ref.WORLD/'engine'))
        from check_instances import check
        comparison_scene=a.expanded.resolve()
        check(comparison_scene,scene)
        print('Matched expanded geometry within CPU tolerances. Placement rounding, '
              'GPU traversal, storage and build costs can differ. No exact image claim.')
    base=ref.inputs(comparison_scene)
    with tempfile.TemporaryDirectory(dir=cache) as d:
        root=Path(d)
        run.build(root/'engine')
        frames=None
        if a.order!='packet':
            frames=root/'frames.json'
            frames.write_text(json.dumps(poses(ref.load(scene/'frames.json'),a.order)))
            hashes['frames.json']=ref.sha(frames)
            base['frames.json']=hashes['frames.json']
        key=a.packet+('-'+a.order if a.order!='packet' else '')
        print('Source, packet',comparison.fingerprint(run.files(root/'engine')),
              comparison.fingerprint(hashes),flush=True)
        for i,mode in enumerate(a.modes):
            config=dict(scene=key,count=a.count,inputs=base,clock=comparison.CLOCK,flags=run.MODES)
            q=run.invoke(root/'engine/world',scene,mode,a.count,0,root/str(i),frames=frames)
            current=ref.inputs(scene)
            control=ref.inputs(comparison_scene) if a.expanded else current
            if frames is not None: current['frames.json']=control['frames.json']=ref.sha(frames)
            if current!=hashes or control!=base: raise ValueError('inputs changed while timing')
            print(key,mode,run.MODES[mode],json.dumps(q),flush=True)
            print(comparison.context(config,q,mode),flush=True)
        if a.split:
            print('Separate stage means excluding first. gpu_ms is camera. Godot split unavailable.')
            for i,mode in enumerate(a.modes):
                print(mode,split(root/'engine/world',scene,frames,mode,a.count,root/f'stage{i}'))

def split(exe,scene,frames,mode,count,dest,coverage=None):
    """Independent GPU commands force waits. Never join these to whole clocks."""
    key='split-'+mode
    run.MODES[key]=run.MODES[mode]+' --stages'
    try:
        run.invoke(exe,scene,key,count,0,dest,frames=frames,coverage=coverage)
    finally:
        del run.MODES[key]
    rows=read(dest/'frames.csv')[1:]
    return {k:float(np.mean([float(r[k]) for r in rows])) for k in
            ('draws','triangles','map_gpu_ms','return_gpu_ms','gpu_ms')}

def replay(scene,cache,order,mode):
    """Check the two known late-prefix failure sites independently."""
    hashes=ref.inputs(scene)
    failed=[]
    with tempfile.TemporaryDirectory(dir=cache) as d:
        root=Path(d)
        run.build(root/'engine')
        frames=None
        if order!='packet':
            frames=root/'frames.json'
            frames.write_text(json.dumps(poses(ref.load(scene/'frames.json'),order)))
        def grab(name,n,start,ids):
            return run.invoke(root/'engine/world',scene,mode,n,start,root/name,ids,frames)
        warm=grab('prefix',33,0,[31,32])
        for i in (31,32):
            fresh=grab(f'cold{i}',1,i,[i])
            e=np.abs(fresh[i].astype('i2')-warm[i])
            changed=int(np.any(e,axis=2).sum())
            print(mode,order,i,'changed pixels',changed,'peak',int(e.max()))
            if changed: failed.append(i)
        if ref.inputs(scene)!=hashes: raise ValueError('inputs changed during replay')
        print('Exact replay only. See world/RESULTS.md for earlier Aspect and external quality. '
              'Godot needs a matching cold versus prefix capture. No timing claim.')
        if failed: raise ValueError(f'cold replay differs at {failed}')

def draw(scene,cache,spp,cpu):
    # Preserve the original indoor conversion. The outdoor adapter reads normals.
    indoor=scene in [(ref.W/'assets'/w).resolve() for w in ('first','second')]
    source=(ref.W/'review/cycles.py').read_text() if indoor else ref.adapter()
    hashes=ref.inputs(scene)
    with tempfile.TemporaryDirectory(dir=cache) as d:
        root=Path(d)
        py=root/'cycles.py'
        py.write_text(source)
        cmd=[os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),
             '-b','--factory-startup','--python-exit-code','1','-P',py,'--',scene,root/'raw',
             '--indices','0','1','31','32','--samples',str(spp)]
        subprocess.run(cmd+(['--cpu'] if cpu else []),check=True)
        for i in PAIRS:
            x,events=ref.codes(root/'raw',i,hashes,hashlib.sha256(source.encode()).hexdigest(),spp)
            ref.write(cache/f'{scene.name}{i}.npy',x,events,i)

def score(scene,cache,players,panels):
    hashes=ref.inputs(scene)
    for i in PAIRS:
        refs,m=ref.checked(cache/f'{scene.name}{i}.npy',hashes,i)
        noise=(refs[1].astype('i2')-refs[2])*.5
        nt=[tile(noise),tile(noise[1]-noise[0])]
        print(json.dumps(dict(pair=i,reference=m['digest'],half_difference=pair_rms(noise))))
        for j,p in enumerate(players):
            c=np.stack([rgb(p/f'{k:06d}.png') for k in (i,i+1)])
            q,tiles=measure(c,refs)
            q['noise_at_worst']=[float(t[y//120,x//120]) for t,(_,x,y) in zip(nt,q['worst'])]
            if panels:
                for k,(_,x,y) in enumerate(q['worst']):
                    panel(panels/f'{j}-{i}-{k}.png',c,refs[0],(x,y))
            print(json.dumps(dict(pair=i,player=p.name,**q)),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scene',type=Path)
    p.add_argument('cache',type=Path,help='existing disposable directory')
    sub=p.add_subparsers(dest='action',required=True)
    f=sub.add_parser('frames',help='print a disposable frames.json override')
    f.add_argument('order',choices=['mixed','jumps'])
    c=sub.add_parser('clock',help='rebuild and time a matching traversal')
    c.add_argument('packet',help='baseline label, e.g. first, second or trail')
    c.add_argument('order',choices=['packet','mixed','jumps'])
    c.add_argument('count',type=int)
    c.add_argument('modes',nargs='+',choices=run.MODES)
    c.add_argument('--split',action='store_true',help='also profile separate GPU commands after whole timings')
    c.add_argument('--expanded',type=Path,help='verify an instanced packet against this expanded Godot input before lookup')
    r=sub.add_parser('replay',help='compare a full prefix against cold poses 31 and 32')
    r.add_argument('order',choices=['packet','mixed','jumps'])
    r.add_argument('mode',nargs='?',default='default',choices=run.MODES)
    d=sub.add_parser('draw')
    d.add_argument('--spp',type=int,required=True)
    d.add_argument('--cpu',action='store_true')
    s=sub.add_parser('score')
    s.add_argument('players',type=Path,nargs='+',help='directories with six-digit native display PNGs')
    s.add_argument('--panels',type=Path,help='existing disposable directory for adverse crops')
    a=p.parse_args()
    if a.action=='replay':
        replay(a.scene.resolve(),a.cache,a.order,a.mode)
    elif a.action=='clock':
        if a.count<2: p.error('at least two requests')
        clock(a.scene.resolve(),a.cache,a)
    elif a.action=='frames':
        sys.stdout.write(json.dumps(poses(ref.load(a.scene/'frames.json'),a.order)))
    elif a.action=='draw':
        if a.spp<1: p.error('positive spp required')
        draw(a.scene.resolve(),a.cache.resolve(),a.spp,a.cpu)
    else:
        score(a.scene.resolve(),a.cache,a.players,a.panels)
