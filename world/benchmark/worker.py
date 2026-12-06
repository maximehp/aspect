"""Private child of routine.py. The parent owns and releases this run's workspace."""
import argparse, json, numpy as np, subprocess, sys, tempfile
from comparison import context,rate
from run import Path,HERE,WORLD,W,load,need,inputs,build,invoke,MODES

def call(*args):
    subprocess.run(args,check=True)

def packet(w,t):
    if w in ('first','second'):
        return W/'assets'/w
    scene=t/w
    call(sys.executable,WORLD/'workloads/garden.py','fixture',scene,*(['--jump'] if w=='jump' else []))
    return scene

def check(a):
    w,t=a.world,a.tmp
    scene=packet(w,t)
    hashes=inputs(scene)
    build(t/'engine')
    ids=[0,1,31,32] if w in ('first','second') else [0,1]
    print("Exact sequence versus cold replay only. Matched previous Aspect, Godot and physical errors missing here. Repeat both players with common captures. See world/RESULTS.md.",flush=True)
    failed=[]
    modes=['default','accelerated','specialized','detail','maps','return','probes','full','near','combined'] if a.extended else ['default','maps','return','probes','near','combined']
    for k in a.mode or modes:
        exe=t/'engine/world'
        with tempfile.TemporaryDirectory(dir=t) as scratch:
            root=Path(scratch)
            sequence=invoke(exe,scene,k,max(ids)+1,0,root/'sequence',ids)
            for i in ids:
                fresh=invoke(exe,scene,k,1,i,root/f'cold{i}',[i])[i]
                diff=np.abs(sequence[i].astype('i2')-fresh)
                pixels=int(np.any(diff,axis=2).sum())
                print(json.dumps(dict(scene=w,mode=k,pose=i,changed_pixels=pixels,
                                      peak=int(diff.max()))),flush=True)
                if pixels: failed.append((k,i))
        need(inputs(scene)==hashes,'scene changed during replay')
    need(not failed,f'sequence and fresh stores differ at {failed}')

def clock(a):
    t=a.tmp
    scene=packet(a.world,t)
    build(t/'build')
    flags=(WORLD/'default.args').read_text().split()
    need(flags==MODES['default'].split(),'launcher changed, review timing flags')
    call(sys.executable,HERE/'run.py','rates',t,
         '--scene',scene,'--out',t/'clock','--pairs','0','--modes','default')
    out=load(t/'clock'/(scene.name+'.json'))
    q=out['rates']['default']
    print(f"{scene.name} at native 4K, {q['n']} completions, mean {rate(q['mean'])}, "
          f"maximum {q['maximum']:.3f} ms, {q['late']} above 25/6 ms",flush=True)
    print(context(out["config"],q,"default"))
    print(json.dumps(q))

def full(t):
    py=sys.executable
    main,report=t/'main',t/'report'
    build(t/'build')
    for w in ('first','second'):
        scene=packet(w,t)
        pairs=['0','31'] if w in ('first','second') else ['0']
        for phase in ('reference','quality','rates','repeat'):
            call(py,HERE/'run.py',phase,t,'--scene',scene,'--out',main,
                 '--pairs',*pairs,'--modes',*MODES)
    call(py,HERE/'power.py',t,main)
    call(py,HERE/'report.py',main,report)
    print((report/'TABLES.md').read_text(),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['check','time','full'])
    p.add_argument('tmp',type=Path)
    p.add_argument('world')
    p.add_argument('--extended',action='store_true')
    p.add_argument('--mode',choices=MODES,action='append')
    a=p.parse_args()
    if a.action=='full': full(a.tmp)
    elif a.action=='time': clock(a)
    else: check(a)
