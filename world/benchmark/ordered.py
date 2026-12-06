"""Replay equal-depth ownership through the normal packet player. All output is temporary."""
from pathlib import Path
import argparse, json, subprocess, sys, tempfile

sys.dont_write_bytecode = True
import run, comparison
from run import np, need

for name, args in {
    'O1':'--optical-effort 1', 'query':'--optical-effort 1 --query-landings',
    'ordered':'--optical-effort 1 --ordered-landings',
    'O20':'--optical-effort 2 --ordered-landings',
    'O21':'--optical-effort 2 --optical-error 1 --ordered-landings',
    'O24':'--optical-effort 2 --optical-error 4 --ordered-landings',
}.items():
    run.MODES[name] = run.LEGACY+' '+args

def times(exe, scene, root):
    modes = ('O1','query','ordered')
    for k in range(4):
        for m in modes[::1 if k%2==0 else -1]:
            dst=root/f'{m}{k}'
            data=run.invoke(exe,scene,m,64,0,dst)
            intervals=run.read(dst/'frames.csv')
            b=float(intervals[0]['begin_us'])
            times=[]
            for row in intervals:
                end=float(row['done_us'])
                times.append((end-b)/1000)
                b=end
            print(json.dumps(dict(room=scene.name,mode=m,ms=times,**data)),flush=True)

def physical(exe, scene, root, refs):
    if refs is None:
        refs=root
        subprocess.run([sys.executable,'-B',run.HERE/'common.py',scene,root,'draw','--spp','16'],
                       check=True,stdout=subprocess.DEVNULL)
    hashes=run.inputs(scene)
    for m in ('O1','ordered'):
        imgs=run.invoke(exe,scene,m,33,0,root/m,[0,1,31,32])
        for i in (0,31):
            x,meta=run.checked(refs/f'{scene.name}{i}.npy',hashes,i)
            samples=sorted((e['frame'],e['seed'],e['spp']) for e in meta['events'] if 'frame' in e)
            need(samples==[(f,k,16) for f in (i,i+1) for k in (2031,2032)],'reference protocol')
            err=np.stack([imgs[i],imgs[i+1]]).astype('i2')-x[0]
            print(scene.name,m,i,run.pair_rms(err),run.worst(run.tile(err)),flush=True)

def changes(paths, other, label):
    # Use signed paired differences before taking magnitudes. Exclude alpha.
    previous = None
    peak = [0,0]
    count = [0,0]
    for i in range(64):
        delta=run.rgb(paths[i]).astype('i2')-run.rgb(other[i])
        for j,e in enumerate([delta] if previous is None else [delta,delta-previous]):
            peak[j]=max(peak[j],int(np.abs(e).max()))
            count[j]+=int(np.count_nonzero(e[...,0]|e[...,1]|e[...,2]))
        previous=delta
    print(label,'peak',peak,'changed',count,flush=True)
    return max(peak)

def owner(image):
    return tuple(int(c) for c in image[1143,617])

def coplanar(exe,root):
    # A mirror at z=2 sees two coincident emissive sheets behind the eye.
    # Source triangle order is fixed while the submitted draw list reverses.
    # With both covered, the earlier triangle wins. Rejecting it reveals green.
    case=root/'equal'
    case.mkdir()
    vertices=[[x,y,z,0,0,-1,0,0] for z in (2,-1) for y in (-4,4) for x in (-4,4)]
    np.array(vertices,'<f4').tofile(case/'vertices.bin')
    ix=np.array([0,1,2,2,1,3],'<u4')
    np.concatenate((ix,ix+4,ix+4)).tofile(case/'indices.bin')
    draws=[dict(first=6*i,count=6,object=0,material=i) for i in range(3)]
    mats=[dict(base=[1]*4,metallic=int(i==0),roughness=.1,cutoff=-1,
               emissive=[int(i==1),int(i==2),0]) for i in range(3)]
    frame=dict(eye=[0]*3,forward=[0,0,1],right=[1,0,0],up=[0,.5625,0],
               lights=[dict(position=[0,0,0],power=[0]*3)],ambient=[0]*3,
               tint=[1]*3,offsets=[[0]*3])
    (case/'frames.json').write_text(json.dumps([frame]))
    for hole in (0,1):
        mats[1].update(base=[1,1,1,1-hole],cutoff=.5)
        for rev in (0,1):
            scene=dict(materials=mats,draws=draws[::-1] if rev else draws)
            (case/'scene.json').write_text(json.dumps(scene))
            rgb=run.invoke(exe,case,'ordered',1,0,root/f'equal{hole}{rev}',[0])[0]
            patch=rgb[970:1090,1740:1860]
            need(np.all(patch[:,:,hole]>0) and not np.any(patch[:,:,1-hole]),'coplanar order')

def reverse(exe,scene,root):
    # Trace both sides of the measured reflected edge at the original
    # shader ray. Quantize first, then solve the 3-D system independently
    # in double. This is a diagnostic ray, never a renderer condition.
    packet=run.load(scene/'scene.json')
    vertices=np.fromfile(scene/packet['vertices'],'<f4').reshape(-1,8)
    indices=np.fromfile(scene/packet['indices'],'<u4')
    origin=np.array([-2.474581957,1.683567166,-.05870242417],'f4')
    origin[0]+=np.float32(.0003)
    w=np.array([.7052673101,-.02574504353,-.7084738016],'f4')
    draw=next(d for d in packet['draws'] if d['first']==3119100)
    start=draw['first']
    times=[]
    for j in (452,457):
        k=start+3*j
        a,b,c=vertices[indices[k:k+3],:3].astype('f8')
        t,u,v=np.linalg.solve(np.stack([w,a-b,a-c],axis=1),a-origin)
        need(t>0 and u>0 and v>0 and u+v<1,'expected an interior crossing')
        times.append(float(t))
    need(times[1]<times[0],'wrong edge order')
    print('incident ray plane distances',times,flush=True)
    # Reverse primitive storage and draw submission independently of labels.
    dest=root/'reversed'
    dest.mkdir()
    for name in run.inputs(scene).keys()-{'scene.json',packet['indices']}:
        (dest/name).symlink_to(scene/name)
    tris=indices[start:start+draw['count']].reshape(-1,3)
    tris[:]=tris[::-1].copy()
    indices.tofile(dest/packet['indices'])
    packet['draws'].reverse()
    (dest/'scene.json').write_text(json.dumps(packet))
    image=run.invoke(exe,dest,'ordered',1,62,root/'reversed-out',[62])[62]
    need(owner(image)==(97,115,108),'owner changed under reversed order')

def check(exe, scene, root):
    import shutil
    captures={}
    failures=[]
    kitchen=scene.name=='second'
    if kitchen: reverse(exe,scene,root)
    poses=run.load(scene/'frames.json')
    jumps=(62,0,32,31,1,62,31,0,32,62)
    frames=root/'jumps.json'
    frames.write_text(json.dumps([poses[i] for i in jumps]))
    for m in ('ordered','O20','O21','O24'):
        out=root/m
        base=run.invoke(exe,scene,m,64,0,out,range(64),paths_only=True)
        if kitchen:
            pixel=owner(run.rgb(base[62]))
            if pixel!=(97,115,108): failures.append((m,62,pixel))
        replay=root/(m+'repeat')
        other=run.invoke(exe,scene,m,64,0,replay,range(64),paths_only=True)
        for i in range(64):
            if run.sha(base[i])==run.sha(other[i]): continue
            diff=run.rgb(base[i]).astype('i2')-run.rgb(other[i])
            if np.any(diff): failures.append((m,'repeat',i,int(np.abs(diff).max())))
        shutil.rmtree(replay)
        images=run.invoke(exe,scene,m,len(jumps),0,root/(m+'jump'),range(len(jumps)),frames,paths_only=True)
        for j,i in enumerate(jumps):
            diff=run.rgb(images[j]).astype('i2')-run.rgb(base[i])
            if np.any(diff): failures.append((m,'jump',j,i,int(np.abs(diff).max())))
        for i in sorted(set(jumps)):
            image=run.invoke(exe,scene,m,1,i,root/(m+'cold'+str(i)),[i])[i]
            diff=image.astype('i2')-run.rgb(base[i])
            if np.any(diff): failures.append((m,'cold',i,int(np.abs(diff).max())))
        if m!='ordered':
            against='ordered' if m=='O20' else 'O20'
            peak=changes(base,captures[against],scene.name+' '+m+' vs '+against)
            if peak>{'O20':1,'O21':1,'O24':4}[m]:
                failures.append((m,'peak',peak))
        if m in ('ordered','O20'): captures[m]=base
        else: shutil.rmtree(out)
        print(scene.name,m,'through this point',failures,flush=True)
    print(scene.name,'failures',failures,flush=True)
    need(not failures,'ordered replay or empirical allowance failed')

def historical(exe,scene,root):
    # Earlier failures also involved contact shadows, rough mirrors and
    # ray shadow maps. Ordered landings do not replace direct visibility.
    for mode,flags in [('contact','--near'), ('shared',''), ('maps','--query-maps')]:
        run.MODES[mode]=run.LEGACY+' --ordered-landings --rough 4 '+flags
        ids=(0,1,31,32)
        prefix=run.invoke(exe,scene,mode,33,0,root/(mode+'start'),ids)
        for r in range(2):
            for i in ids:
                a=run.invoke(exe,scene,mode,1,i,root/f'{mode}{r}-{i}',[i])[i]
                delta=a.astype('i2')-prefix[i]
                print(mode,r,i,'changed',int(np.any(delta,axis=2).sum()),
                      'peak',int(np.abs(delta).max()),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['time','physical','check','history'])
    p.add_argument('--engine',type=Path,help='directory of a previously frozen build')
    p.add_argument('--rooms',nargs='+',choices=['first','second'],default=['first','second'])
    p.add_argument('--refs',type=Path,help='paired Cycles cache from the optical sweep')
    a=p.parse_args()
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)
        engine=a.engine.resolve() if a.engine else root/'build'
        if not a.engine: run.build(engine)
        if a.action=='check': coplanar(engine/'world',root)
        h=run.files(engine)
        print('engine',comparison.fingerprint(h),'binary',run.sha(engine/'world'),flush=True)
        for room in a.rooms:
            scene=run.W/'assets'/room
            inputs=run.inputs(scene)
            with tempfile.TemporaryDirectory(dir=root) as tmp:
                args=(engine/'world',scene,Path(tmp))
                if a.action=='time': times(*args)
                if a.action=='physical': physical(*args,a.refs)
                if a.action=='check': check(*args)
                if a.action=='history': historical(*args)
            need(inputs==run.inputs(scene) and h==run.files(engine),'source drift')

if __name__=='__main__':main()
