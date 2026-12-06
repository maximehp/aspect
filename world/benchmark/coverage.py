"""Compare complete native camera work with and without primitive ownership."""
import argparse,json,re,shutil,sys,subprocess
from pathlib import Path
sys.dont_write_bytecode=True
import residual as r
from residual import run,np,need,b
modes=['o1','ray']
for k in modes:run.MODES[k+'Owner']=run.MODES[k]+' --camera-owner'

def ties(exe,d):
    # A rejected green cutout is nearer. The two other sheets exchange
    # first place only when blue moves strictly in front of red.
    d.mkdir()
    np.array([[x,y,2,0,0,-1,0,0] for x,y in [(-1,-1),(1,-1),(0,1)]],'<f4').tofile(d/'vertices.bin')
    np.array([0,2,1]*3,'<u4').tofile(d/'indices.bin')
    mats=[dict(base=[0,0,0,int(i!=1)],roughness=.7,metallic=0,cutoff=.5 if i==1 else -1,
               emissive=[int(j==i) for j in range(3)]) for i in range(3)]
    draws=[dict(first=i*3,count=3,material=m,object=m) for i,m in enumerate((1,0,2))]
    (d/'scene.json').write_text(json.dumps(dict(materials=mats,draws=draws)))
    (d/'frames.json').write_text(json.dumps([dict(eye=[0,0,0],forward=[0,0,1],right=[1,0,0],
        up=[0,.5625,0],lights=[dict(position=[-1,0,0],power=[0]*3)],tint=[1]*3,ambient=[0]*3,
        offsets=[[0,0,0],[0,0,-.4],[0,0,z]]) for z in (0,-.2,0)]))
    old=None
    for m in ('o1','o1Owner'):
        ims=run.invoke(exe,d,m,3,0,d/m,range(3))
        need([int(x[1080,1920].argmax()) for x in ims.values()]==[0,2,0],'tie order')
        if old is not None:need(all(np.array_equal(old[i],ims[i]) for i in ims),'tie image')
        old=ims
    print('cutout and tie fixture passed',flush=True)

def clocks(exe,d,t,rounds,cross=False):
    ks=[q for k in modes for q in (k,k+'Owner')]
    if cross:
        t.mkdir()
        ks=[k+'Owner' for k in r.routes]
        for k,v in r.routes.items():run.MODES[k+'Owner']=v+' --camera-owner'
    for n in range(rounds):
        for k in ks[::1 if n%2==0 else -1]:
            dest=t/f'{n}-{k}'
            q=run.invoke(exe,d,k,64,0,dest)
            rows=run.read(dest/'frames.csv')
            gpu=np.array([float(x['gpu_ms']) for x in rows])
            dt=np.diff([float(rows[0]['begin_us'])]+[float(x['done_us']) for x in rows])/1000
            print('whole',n,k,[s.splitlines()[0] for s in q['power']],
                  {v:q[v] for v in ('mean','fps','gpu','launch_first','metal','rss')},
                  'p95/99',np.percentile(dt,[95,99],method='higher'),
                  'close/wide gpu',gpu[1:32].mean(),gpu[32:48].mean(),flush=True)

def split(exe,d,t):
    poses=json.loads((d/'frames.json').read_text())
    subset=t/'selected.json'
    subset.write_text(json.dumps([poses[i] for i in (0,0,1,31,32,33,47,48,63)]))
    for k in modes:
        for m in (k,k+'Owner'):
            dest=t/m
            power=r.power()
            log=subprocess.check_output([exe,'--legacy-packet','--scene',d/'scene.json','--frames',subset,
                 '--out',dest,*run.MODES[m].split(),'--stages'],text=True)
            rows=run.read(dest/'frames.csv')[1:]
            prep=re.findall(r'coverage_gpu_ms=([0-9.]+)',log)
            print('split',m,power,r.power(),np.mean([[float(row[f]) for f in
                  ('map_gpu_ms','return_gpu_ms','gpu_ms')] for row in rows],axis=0),
                  'coverage',np.mean(list(map(float,prep[1:]))) if prep else 0,flush=True)

def audit(exe,d,t):
    # Replace only host PNG export in a separate disposable build.
    src=t/'hash'
    shutil.copytree(exe.parent,src)
    mm=src/'world.mm'
    s=mm.read_text()
    i=s.index('    auto provider=CGDataProviderCreateWithCFData')
    j=s.index('\n}',i)
    mm.write_text('#include <CommonCrypto/CommonDigest.h>\n'+s[:i]+r'''
    unsigned char h[CC_SHA256_DIGEST_LENGTH];
    CC_SHA256(bytes.bytes,(CC_LONG)bytes.length,h);
    printf("store ");
    for(auto b:h)printf("%02x",b);
    puts("");'''+s[j:])
    subprocess.run(['sh',src/'build.sh'],check=True)
    def stores(k):
        log=subprocess.check_output([src/'world','--legacy-packet','--scene',d/'scene.json','--out',t/('hash-'+k),
                     *run.MODES[k].split(),'--capture','--count','64'],text=True)
        h=re.findall(r'^store (\w{64})$',log,re.M)
        need(len(h)==64,'missing stores')
        return h
    for k in modes:
        changed=[i for i,(p,q) in enumerate(zip(stores(k),stores(k+'Owner'))) if p!=q]
        print('different native stores',k,changed,flush=True)
        if changed:
            # Compare one discrepant frame after replaying its exact prefix.
            i=changed[0]
            a,c=[run.invoke(exe,d,m,i+1,0,t/('check-'+m),[i])[i].astype('i2') for m in (k,k+'Owner')]
            print('repeat',i,np.any(a!=c,axis=2).sum(),np.max(abs(a-c)),run.rms(a-c),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--packet',type=Path,help='reuse a prepared public Sponza packet')
    p.add_argument('--build',type=Path,help='reuse a frozen build directory')
    p.add_argument('--actions',nargs='+',choices=['smoke','time','split','audit','cross'],default=['smoke','time','split','audit'])
    p.add_argument('--rounds',type=int,default=2)
    a=p.parse_args()
    def work(t):
        d=a.packet or t/'sponza'
        if not a.packet:r.packet(r.fetch(t),d)
        build=a.build or t/'build'
        if not a.build:run.build(build)
        exe=build/'world'
        print('engine',b.c.comparison.fingerprint(run.files(build)),flush=True)
        if 'smoke' in a.actions:
            ties(exe,t/'ties')
            for k in modes:run.invoke(exe,d,k+'Owner',2,0,t/('smoke-'+k))
        if 'time' in a.actions:clocks(exe,d,t,a.rounds)
        if 'cross' in a.actions:clocks(exe,d,t/'cross',a.rounds,True)
        if 'split' in a.actions:split(exe,d,t)
        if 'audit' in a.actions:audit(exe,d,t)
    return r.scratch.managed(work)
if __name__=='__main__':sys.exit(main())
