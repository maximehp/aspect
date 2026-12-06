"""Compare ordered optical hits with an outward-rounded depth window."""
import argparse, json, shutil, subprocess, sys, tempfile
from pathlib import Path

sys.dont_write_bytecode=True
import ordered, run, comparison
from run import np, need

run.MODES['window']=run.MODES['O1']+' --window-landings'

run.MODES['local']=run.MODES['O1']+' --local-landings'

def time(exe,scene,root):
    modes=('O1','ordered','window','local')
    for k in range(4):
        for mode in modes[::1 if k%2==0 else -1]:
            dst=root/f'{mode}{k}'
            data=run.invoke(exe,scene,mode,64,0,dst)
            rows=run.read(dst/'frames.csv')
            t0=float(rows[0]['begin_us'])
            d=np.diff([t0]+[float(r['done_us']) for r in rows])*.001
            print(json.dumps(dict(room=scene.name,mode=mode,ms=d.tolist(),**data)),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['time','check','counts','isolate','boxes','edges','local'])
    p.add_argument('--engine',type=Path)
    p.add_argument('--rooms',nargs='+',choices=['first','second'],default=['first','second'])
    a=p.parse_args()
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)
        eng=a.engine.resolve() if a.engine else root/'build'
        if not a.engine:run.build(eng)
        h=run.files(eng)
        binary=run.sha(eng/'world')
        print('engine',comparison.fingerprint(h),'binary',binary,flush=True)
        for room in a.rooms:
            scene=run.W/'assets'/room
            inputs=run.inputs(scene)
            with tempfile.TemporaryDirectory(dir=root) as tmp:
                globals()[a.action](eng/'world',scene,Path(tmp))
            need(inputs==run.inputs(scene) and h==run.files(eng) and binary==run.sha(eng/'world'),'drift')

def check(exe,scene,root):
    standard=run.MODES['ordered']
    failures=[]
    for mode in ('ordered','window'):
        run.MODES['ordered']=run.MODES[mode]
        d=root/mode
        d.mkdir()
        ordered.coplanar(exe,d)
        if scene.name=='second':
            ordered.reverse(exe,scene,d)
    run.MODES['ordered']=standard
    ids=range(64)
    poses=run.load(scene/'frames.json')
    jumps=(62,0,32,31,1,62,31,0,32,62)
    frames=root/'jumps.json'
    frames.write_text(json.dumps([poses[i] for i in jumps]))
    ref=run.invoke(exe,scene,'ordered',64,0,root/'truth',ids,paths_only=True)
    for mode in ('ordered','window','window'):
        def compare(path,i):
            if run.sha(path)==run.sha(ref[i]):return
            delta=run.rgb(path).astype('i2')-run.rgb(ref[i])
            if np.any(delta):
                failures.append((mode,i,int(np.any(delta,axis=2).sum()),int(np.abs(delta).max())))
        with tempfile.TemporaryDirectory(dir=root) as tmp:
            out=Path(tmp)
            images=run.invoke(exe,scene,mode,64,0,out/'repeat',ids,paths_only=True)
            for i in ids:compare(images[i],i)
            print(scene.name,mode,'prefix failures',failures[:10],flush=True)
            images=run.invoke(exe,scene,mode,len(jumps),0,out/'jump',range(len(jumps)),frames,paths_only=True)
            for i,j in enumerate(jumps):compare(images[i],j)
            for i in sorted(set(jumps)):
                compare(run.invoke(exe,scene,mode,1,i,out/f'cold{i}',[i],paths_only=True)[i],i)
    if scene.name=='second':need(ordered.owner(run.rgb(ref[62]))==(97,115,108),'wrong owner')
    print(scene.name,'disagreements',len(failures),failures[:12],flush=True)
    need(not failures,'window replay disagrees with ordered')

def counts(exe,scene,root):
    # Diagnostic only. Add a GPU address to the frame argument in a disposable
    # build. Keep atomics, extra storage and residency out of timed pipelines.
    src=root/'counter'
    src.mkdir(parents=True)
    for name in run.files(exe.parent):
        shutil.copy2(exe.parent/name,src/name)
    def insert(file,key,addition):
        path=src/file
        code=path.read_text()
        need(code.count(key)==1,'review counter hook '+key)
        path.write_text(code.replace(key,key+addition))
    insert('shared.h','fog,fogOptions,tone,grade;',"""
#ifdef __METAL_VERSION__
    device atomic_uint *stats;
#else
    uint64_t stats;
#endif
""")
    def host(key,code):insert('world.mm',key,code)
    host('id<MTLDevice> dev=MTLCreateSystemDefaultDevice();',
         'id<MTLBuffer> stats=[dev newBufferWithLength:32 options:MTLResourceStorageModeShared];')
    host('draws=submitted=0;','a.stats=stats.gpuAddress;')
    host('[enc setFragmentBuffer:hits.starts offset:0 atIndex:7];[enc setFragmentBuffer:hits.records offset:0 atIndex:8];\n                ',
         '[enc useResource:stats usage:MTLResourceUsageRead|MTLResourceUsageWrite stages:MTLRenderStageFragment];')
    host('[e setBuffer:hits.starts offset:0 atIndex:7];','[e useResource:stats usage:MTLResourceUsageRead|MTLResourceUsageWrite];')
    host('if(countOptics)engine.optical.collect();',
         'auto stats=(uint32_t*)engine.stats.contents;printf("counts");for(int i=0;i<8;i++){printf(" %u",stats[i]);stats[i]=0;}puts("");')
    def count(key,i):
        insert('world.metal',key,f' atomic_fetch_add_explicit(a.stats+{i},1u,memory_order_relaxed);')
    count('Candidate h={}; bool found=false;',0)
    count('if(nearest.type==intersection_type::none)return Landing{};',1)
    count('lower=max(lower,as_type<float>(bits-1u));',2)
    count('q.reset(ray(origin,w,lower,upper),scene,255,params);\n        while(q.next()){',3)
    count('if(refine){',4)
    count('#endif\n#endif\n            if(!coversLanding(c,vertices,indices,starts,batches))continue;',5)
    count('Landing s={};\n        if(!found)return s;',6)
    if 'DISJOINT_N' in (src/'shared.h').read_text():
        insert('world.metal','unique=occupied==(g==h.instance_id?key:0u);\n        }\n    }',
               '\n    if(unique)atomic_fetch_add_explicit(a.stats+7,1u,memory_order_relaxed);')
    subprocess.run(['sh',src/'build.sh'],check=True)
    for mode in ('ordered','window'):
        log=subprocess.check_output([src/'world','--legacy-packet','--scene',scene/'scene.json','--out',root/mode,
            '--count','64',*run.MODES[mode].split()],text=True)
        rows=np.array([[int(x) for x in line.split()[1:]] for line in log.splitlines() if line.startswith('counts ')])
        need(rows.shape==(64,8) and 0<rows[:,6].sum()<=rows[:,0].sum(),'invalid instrumentation')
        print(scene.name,mode,'sum over 64 calls, native hits, narrow, candidates, residual comparisons, admitted, returns, grid skips',rows.sum(0),flush=True)

def edges(exe,scene,root):
    # Overlap two emissive interiors one to eight depth ULPs apart.
    # Both cover the checked patch. The nearer one must win regardless
    # of submission. This defeats an edge-only test on interiors.
    ordered.coplanar(exe,root)
    d=root/'equal'
    packet=run.load(d/'scene.json')
    packet['materials'][1].update(base=[1]*4,cutoff=-1)
    vertices=np.fromfile(d/'vertices.bin','<f4').reshape(-1,8)
    ix=np.fromfile(d/'indices.bin','<u4')
    ix[12:]+=4
    ix.tofile(d/'indices.bin')
    for ulps in (-8,-1,1,8):
        moved=vertices[4:].copy()
        moved[:,2]+=ulps*np.spacing(np.float32(5))
        np.vstack([vertices,moved]).tofile(d/'vertices.bin')
        for rev in range(2):
            packet['draws'].reverse()
            (d/'scene.json').write_text(json.dumps(packet))
            for mode in ('ordered','window','local'):
                dest=root/f'{mode}{ulps}-{rev}'
                image=run.invoke(exe,d,mode,1,0,dest,[0])[0]
                patch=image[970:1090,1740:1860]
                good=int(ulps>0)
                wrong=int(np.count_nonzero((patch[:,:,good]==0)|(patch[:,:,1-good]!=0)))
                print('interior',ulps,rev,mode,'wrong',wrong,flush=True)
                if mode=='ordered':
                    ref=image
                else:
                    print('full disagreements',np.any(ref!=image,axis=2).sum(),flush=True)
                    if mode=='window':need(np.array_equal(ref,image),'window changed ordered output')
                    if mode=='local':need(not wrong,'local chose farther surface')
                if abs(ulps)==8:need(not wrong,'incorrect separated order')

def boxes(exe,scene,root):
    isolate(exe,scene,root,True)

def isolate(exe,scene,root,boxes=False):
    import isolation
    paths={'window':exe}
    for n in (32,128):
        d=root/str(n)
        isolation.build(exe.parent,d,n,boxes)
        paths[str(n)]=d/'world'
    for trial in range(2):
        for name,binary in list(paths.items())[::1 if trial==0 else -1]:
            result=run.invoke(binary,scene,'window',64,0,root/f'time-{name}-{trial}')
            print(json.dumps(dict(room=scene.name,grid=name,trial=trial,**result)),flush=True)
    ids=(0,1,31,32,62)
    ref=run.invoke(exe,scene,'ordered',63,0,root/'truth',ids)
    for name,binary in list(paths.items())[1:]:
        d=binary.parent
        imgs=run.invoke(binary,scene,'window',63,0,d/'sample',ids)
        print('grid',name,'peak',max(int(abs(imgs[i].astype('i2')-ref[i]).max()) for i in ids),flush=True)
        log=subprocess.check_output([binary,'--legacy-packet','--scene',scene/'scene.json','--out',d/'load',
                                     '--count','1',*run.MODES['window'].split()],text=True)
        print(next(l for l in log.splitlines() if l.startswith('isolation_us=')))
        counts(binary,scene,d)

def local(exe,scene,root):
    standard=run.MODES['ordered']
    run.MODES['ordered']=run.MODES['local']
    ordered.coplanar(exe,root)
    if scene.name=='second':ordered.reverse(exe,scene,root)
    run.MODES['ordered']=standard
    ids=range(64)
    ref=run.invoke(exe,scene,'ordered',64,0,root/'ref',ids,paths_only=True)
    candidate=run.invoke(exe,scene,'local',64,0,root/'new',ids,paths_only=True)
    changes=[]
    for i in ids:
        if run.sha(ref[i])==run.sha(candidate[i]):continue
        delta=np.abs(run.rgb(ref[i]).astype('i2')-run.rgb(candidate[i])).max(axis=-1)
        if delta.any():
            y,x=np.unravel_index(delta.argmax(),delta.shape)
            changes.append(list(map(int,(i,np.count_nonzero(delta),delta[y,x],x,y))))
    print(scene.name,'changed',changes,flush=True)
    if scene.name=='second':need(ordered.owner(run.rgb(candidate[62]))==(97,115,108),'local missed reflected edge')
    jumps=(62,0,32,31,1,62,31,0,32,62)
    poses=run.load(scene/'frames.json')
    f=root/'jumps.json'
    f.write_text(json.dumps([poses[i] for i in jumps]))
    replay=run.invoke(exe,scene,'local',len(jumps),0,root/'replay',range(len(jumps)),f,paths_only=True)
    for j,i in enumerate(jumps):
        need(np.array_equal(run.rgb(replay[j]),run.rgb(candidate[i])),'changed on jump')

if __name__=='__main__':main()
