"""Paired dynamic World ablation. Keep compact stdout, dispose all render files."""
import argparse, hashlib, shutil, subprocess, sys
from pathlib import Path
sys.dont_write_bytecode = True
from town import common, comparison, godot, ids, need, np, run, scratch

routes = ('legacy', 'O1', 'dark', 'both', 'packed', 'combined')
run.MODES['dark'] = run.MODES['legacy'] + ' --skip-dark'
run.MODES['both'] = run.MODES['O1'] + ' --skip-dark'
run.MODES['packed'] = run.MODES['legacy'] + ' --pack-dark'
run.MODES['combined'] = run.MODES['O1'] + ' --pack-dark'
rooms = ('town_view', 'first', 'second')
def gap(name, aspect, external):
    # For the AC comparisons documented in INTEGRATED.md only. This never
    # tests fidelity or updates a roster decision.
    budgets = external / np.array([3.,5.])
    print(name,'historical external clock only, external ms/FPS, speed ratio, 3/5 budgets, signed gaps ms',
          external,1000/external,external/aspect,budgets,aspect-budgets)

def power(q):
    a, b = [x.splitlines()[0] for x in q['power']]
    need(a == b, 'power changed')
    return a

def time(t, exe, scene):
    # Williams design balances position and immediate predecessor.
    data = {k: [] for k in routes}
    sources = set()
    for i in range(6):
        for j in (0, 1, 5, 2, 4, 3):
            k = routes[(i+j)%6]
            d = t/f'{i}-{k}'
            q = run.invoke(exe, scene, k, 64, 0, d)
            sources.add(power(q))
            rows = run.read(d/'frames.csv')
            dt = np.diff([float(rows[0]['begin_us'])]+[float(r['done_us']) for r in rows])/1000
            data[k].append((dt,q))
    need(len(sources)==1, 'mixed power')
    print(q['device'], sources)
    rates = {}
    for k, trials in data.items():
        dt = np.stack([x for x,q in trials])
        rates[k] = dt.mean(1)
        def col(n): return np.array([q[n] for x,q in trials])
        print(k, 'ms fps range p95/99 warm GPU first inclusive64 RSS Metal',
              np.round([dt.mean(),1000/dt.mean(),min(rates[k]),max(rates[k]),
              *np.percentile(dt,[95,99],method='higher'),dt[:,1:].mean(),col('gpu').mean(),
              col('launch_first').mean(),(col('launch_first').mean()+63*dt[:,1:].mean())/64,
              col('rss').max()/1e6,col('metal').max()/1e6],5))
    for a,b in [('legacy','O1'),('legacy','dark'),('O1','both'),('dark','both'),('legacy','both'),
                ('legacy','packed'),('O1','combined'),('packed','combined'),('legacy','combined')]:
        x,y = rates[a],rates[b]
        print(a,b,'ratio range wins',x.mean()/y.mean(),(x/y).min(),(x/y).max(),sum(x>y))
    print('packed interaction ms',np.mean(rates['combined']+rates['legacy']-rates['packed']-rates['O1']))
    print('branch interaction ms',np.mean(rates['both']+rates['legacy']-rates['dark']-rates['O1']),flush=True)
    expected={'town_view':'bfeb50a6347dc156','first':'723a5f7dbb813ec6','second':'33ecc1ca35196df1'}
    if ('AC Power' in next(iter(sources)) and q['device']==comparison.DEVICE
            and comparison.fingerprint(run.inputs(scene)).startswith(expected[scene.name])):
        ext={'town_view':3.57506,'first':4.496172,'second':5.613922}[scene.name]
        for k in routes:
            gap(k,rates[k].mean(),ext)
    for k in ('O1','both','combined'):
        print(k, 'split return GPU ms', [common.split(exe,scene,None,k,64,t/f'split-{i}-{k}')['return_gpu_ms'] for i in range(3)],flush=True)

def images(t, exe, scene):
    # Hash native BGRA after completion in a disposable host build. No shader,
    # resource format, draw, input or GPU workload changes. Store RGB only at
    # the four historical reference poses and on replay of differing hashes.
    d=t/'reader'
    shutil.copytree(exe.parent,d)
    mm=d/'world.mm'
    s=mm.read_text()
    anchor='if(countOptics)engine.optical.collect();'
    need(s.count(anchor)==1,'reader anchor')
    mm.write_text('#include <CommonCrypto/CommonDigest.h>\n'+s.replace(anchor,r'''
        NSMutableData *bytes=[NSMutableData dataWithLength:W*H*4];
        [engine.target getBytes:bytes.mutableBytes bytesPerRow:W*4
              fromRegion:MTLRegionMake2D(0,0,W,H) mipmapLevel:0];
        unsigned char digest[CC_SHA256_DIGEST_LENGTH];
        CC_SHA256(bytes.bytes,(CC_LONG)bytes.length,digest);
        printf("native-store ");
        for(auto b:digest)printf("%02x",b);
        printf("\n");
    '''))
    subprocess.run(['sh',d/'build.sh'],check=True)
    for ordered in (False,True):
        hashes={}
        for k in ('O1','both','combined'):
            name=k+('-ordered' if ordered else '-ordinary')
            run.MODES[name]=run.MODES[k]+(' --ordered-landings' if ordered else '')
            out=t/name
            cmd=[d/'world','--legacy-packet','--scene',scene/'scene.json','--out',out,
                 '--count','64',*run.MODES[name].split()]
            if k=='O1':
                for i in ids:cmd.extend(['--save-frame',str(i)])
            log=subprocess.check_output(cmd,text=True)
            hashes[k]=[x for x in log.splitlines() if x.startswith('native-store ')]
            need(len(hashes[k])==64 and 'native=3840x2160' in log,'missing native stores')
            if k=='O1':
                h=hashlib.sha256()
                for i in ids:
                    a=run.rgb(out/f'{i:06d}.png')
                    need(a.shape==(2160,3840,3),'native')
                    h.update(hashlib.sha256(a.tobytes()).digest())
                print('ordered',ordered,'O1 fingerprint',h.hexdigest()[:16],flush=True)
                base=name
                continue
            changed=[i for i in range(64) if hashes[k][i]!=hashes['O1'][i]]
            print(name,'different original stores',changed,flush=True)
            if changed:
                files=[run.invoke(exe,scene,key,64,0,t/f'replay-{name}-{key}',changed,
                                  paths_only=True) for key in (base,name)]
                for i in changed:
                    a,b=[run.rgb(f[i]) for f in files]
                    print('new replay',i,'different RGB pixels',np.any(a!=b,axis=-1).sum(),
                          'peak',abs(a.astype('i2')-b).max(),flush=True)
                    for y,x in np.argwhere(np.any(a!=b,axis=-1))[:4]:
                        print('x y, O1 RGB, candidate RGB',x,y,a[y,x],b[y,x])

def census(t,exe,scene):
    # Diagnostic build reads the donor list only after the completion wait.
    # Keep this separate from timing and never touch the checkout.
    import shutil
    d=t/'diagnostic'
    shutil.copytree(exe.parent,d)
    mm=d/'world.mm'
    s=mm.read_text()
    for old,new in [
        ('capacity*PER_LIGHT*sizeof(Donor) options:MTLResourceStorageModePrivate',
         'capacity*PER_LIGHT*sizeof(Donor) options:MTLResourceStorageModeShared'),
        ('if(countOptics)engine.optical.collect();','''
        auto src=(const Donor*)engine.donors.contents;
        int n=engine.a.lightCount*PER_LIGHT, kept=0;
        int limit=packDark?int(src[0].rho.w):n;
        check(limit>=0&&limit<=n,@"packed count");
        unsigned long long hash=14695981039346656037ULL;
        for(int j=0;j<limit;j++){
            if(src[j].flux.x==0&&src[j].flux.y==0&&src[j].flux.z==0)continue;
            ++kept;
            auto p=reinterpret_cast<const unsigned char*>(&src[j]);
            for(size_t b=0;b<3*sizeof(float4);b++)hash=(hash^p[b])*1099511628211ULL;
        }
        check(!packDark||limit==kept,@"retained black");
        printf("dark %d %d %llu\\n",n-kept,n,hash);
        ''')]:
        need(s.count(old)==1,'diagnostic anchor')
        s=s.replace(old,new)
    mm.write_text(s)
    subprocess.run(['sh',d/'build.sh'],check=True)
    poses=run.load(scene/'frames.json')[:64]
    if scene.name=='town_view':
        # All black, then a single active colour channel, then ordinary relighting.
        poses.extend([dict(poses[0],power=[0]*3,power2=[0]*3),
                      dict(poses[0],power=[0,0,1],power2=[0]*3),poses[0]])
    run.put(t/'poses.json',poses)
    signatures=[]
    for k in ('both','combined'):
        log=subprocess.check_output([d/'world','--legacy-packet','--scene',scene/'scene.json','--out',t/k,
                                     '--frames',t/'poses.json','--count',str(len(poses)),
                                     '--ordered-landings',*run.MODES[k].split()],text=True)
        signatures.append([x.split()[1:] for x in log.splitlines() if x.startswith('dark ')])
    need(signatures[0]==signatures[1],'changed ordered donor sequence')
    a=np.array([r[:2] for r in signatures[0]],dtype=int)
    need(a.shape==(len(poses),2),'counts')
    if scene.name=='town_view':
        need(a[64,0]==a[64,1] and a[65,0]<a[65,1] and signatures[0][66]==signatures[0][0],'reactivation')
    a=a[:64]
    print('dark total',a.sum(0),'range',a.min(0),a.max(0))

def contact(t,exe,scene):
    # Replay the known near-tie after precisely the ordinary packet prefix.
    for j in range(3):
        a=[run.invoke(exe,scene,k,63,0,t/(k+str(j)),[62])[62]
           for k in ('O1','both','combined')]
        print(j,[x[1143,617] for x in a],
              [np.argwhere(np.any(x!=a[0],axis=-1))[:3] for x in a])

def main(t):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('time','images','census','contact','town-godot'))
    p.add_argument('rooms',nargs='*',default=list(rooms))
    args=p.parse_args()
    if args.action=='time':
        print('Archived no-swap game clocks on their own trajectories')
        gap('First Gems native',3.695,3.320)
        gap('I Am Good compatibility after initial draw',15.411,5.241)
        gap('I Am Good compatibility including initial draw',32.522,5.301)
    if args.action=='town-godot':
        times=[]
        for i in range(3):
            d=t/str(i)
            m=godot(d,'fast',False)
            rows=run.read(d/'frames.csv')
            print(m['binary_sha256'],m['power_before'],m['power_after'])
            need(len(rows)==64,'Godot length')
            times.append((float(rows[-1]['done_us'])-float(rows[0]['begin_us']))/64000)
        print(times,np.mean(times),1000/np.mean(times))
        return
    exe=t/'build/world'
    run.build(exe.parent)
    print('build',comparison.fingerprint(run.files(exe.parent)),flush=True)
    if args.action=='contact':
        return contact(t,exe,run.W/'assets/second')
    for room in args.rooms:
        need(room in rooms,'public packet required')
        scene=run.W/'assets'/room
        h=run.inputs(scene)
        print(room,comparison.fingerprint(h),run.changes(scene,64),flush=True)
        d=t/room
        d.mkdir()
        dict(time=time,images=images,census=census)[args.action](d,exe,scene)
        need(h==run.inputs(scene),'input drift')

if __name__=='__main__':sys.exit(scratch.managed(main))
