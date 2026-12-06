"""Native Meridian comparison. The normal command always uses disposable scratch."""
from pathlib import Path
import argparse,csv,hashlib,json,math,os,re,shutil,subprocess,sys,tempfile,time
from PIL import Image,ImageDraw
import numpy as np
import meridian as m

HERE=Path(__file__).resolve().parent
WORLD=HERE.parents[1]
BENCH=WORLD.parent/'benchmarks/aspect-world'
sys.path.insert(0,str(WORLD/'benchmark'))
import run,scratch
FLAGS='--auto --layered --reflect --normals --glass'.split()
CASES={'quad':(0,0),'sector':(0,20),'32':(32,0),'128':(128,0),'512':(512,0),'adaptive':(-100,0),'fine':(-10,0),'tight':(0,64)}
N=64

def setup(t):
    run.build(t/'build')
    print('engine',hashlib.sha256(json.dumps(run.files(t/'build'),sort_keys=True).encode()).hexdigest())
    for k,config in CASES.items():
        t0=time.monotonic()
        m.make(t/k,*config)
        print('generated',k,round((time.monotonic()-t0)*1000,2),'ms',sum(f.stat().st_size for f in (t/k).iterdir()))

def world(t,k,out,count,keep=(),extra=(),scene=None,query=False):
    playing='--window' in extra or '--exercise' in extra
    flags=['--hard-rays'] if playing else ['--legacy-packet',*(['--query-landings'] if query else []),*FLAGS]
    args=[t/'build/world','--scene',(scene or t/k)/'scene.json','--out',out,'--count',str(count),*flags,*extra]
    for i in keep:args+=['--save-frame',str(i)]
    log=subprocess.check_output(args,text=True)
    assert 'native=3840x2160' in log and ('transport=hard-rays' if playing else 'layered=1') in log
    return log

def godot(t,out,capture=False):
    poses=list(range(2 if capture else N))
    subprocess.run([sys.executable,BENCH/'third-party/run.py',t/'adaptive','fast',
                    'capture' if capture else 'rate',out,'--poses',','.join(map(str,poses))],check=True)
    return json.loads((out/'receipt.json').read_text())

def times(t,query=False):
    stats={k:[] for k in list(CASES)+([] if query else ['godot'])}
    print(run.power())
    for j in range(2):
        for k in list(stats)[::1-2*j]:
            out=t/f'rate-{k}-{j}'
            if k=='godot':
                a=godot(t,out)
                print(k,a['timing'],a['max_rss_bytes'])
                continue
            log=world(t,k,out,N,query=query)
            rows=list(csv.DictReader((out/'frames.csv').open()))
            assert list(map(lambda r:int(r['frame']),rows))==list(range(N))
            col=lambda key:np.array([float(r[key]) for r in rows])
            get=lambda key:float(re.search(key+r'=(\d+(?:\.\d+)?)',log)[1])
            dt=np.diff([col('begin_us')[0],*col('done_us')])/1000
            stats[k].append(dt)
            print(k,j,'mean',dt.mean(),'gpu',col('gpu_ms').mean(),'update',(col('updated_us')-col('begin_us')).mean()/1000,
                  'first',col('done_us')[0]/1000,'tris',get('triangles'),'device',col('allocated_bytes').max(),'RSS',get('maxrss_bytes'),flush=True)
    for k,rows in stats.items():
        if not rows:continue
        x=np.concatenate(rows)
        print(k,x.mean(),1000/x.mean(),np.quantile(x,[.95,.99,1],method='inverted_cdf'),sum(x>25/6))
    print(run.power())

def cycles(t):
    # Adapt only the light list and tangent-space normal texture of the common
    # independent importer. Keep the physical integrator and display unchanged.
    src=(BENCH/'review/cycles.py').read_text()
    def edit(old,new):
        nonlocal src
        if src.count(old)!=1:raise ValueError('review changed Cycles adapter')
        src=src.replace(old,new)
    edit("for k in ('key','fill')","for k in ('key','fill','rim')")
    edit("for l,suffix in zip(lights,['','2']):\n        l.location=f['light'+suffix]\n        power=f['power'+suffix]",
         "for l,q in zip(lights,f['lights'],strict=True):\n        l.location=q['position']\n        power=q['power']")
    edit("key=(name,k=='mrTexture')","key=(name,k in ('normal','mrTexture'))")
    edit("    b=tex('texture')","""    normal=tex('normal')
    if normal:
        nm=n.new('ShaderNodeNormalMap')
        link(normal.outputs[0],nm.inputs['Color'])
        link(nm.outputs[0],bs.inputs['Normal'])
    b=tex('texture')""")
    p=t/'cycles.py';p.write_text(src)
    subprocess.run([os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),
                    '-b','--factory-startup','--python-exit-code','1','-P',p,'--',t/'adaptive',t/'reference','--samples','8'],
                   check=True,stdout=subprocess.DEVNULL)

def ownership(frame):
    """Independent double ray/plane hits. Compare authored and inscribed supports."""
    f=m.pose(frame)
    rng=np.random.default_rng(46+frame)
    n=48000
    x=(rng.integers(3840,size=n)+.5)/1920-1
    y=1-(rng.integers(2160,size=n)+.5)/1080
    w=np.array(f['forward'])+x[:,None]*f['right']+y[:,None]*f['up']
    names=['exact','32','128','512','adaptive','fine']
    distance=np.full((len(names),n),np.inf)
    owner=np.full_like(distance,-1,dtype=int)
    for i,b in enumerate(m.observatory()['ellipses']):
        p=np.array(b['center'])+f['offsets'][b['object']]-f['eye']
        u,v=np.array([b['u'],b['v']])
        normal=np.cross(u,v)
        with np.errstate(divide='ignore',invalid='ignore'):
            t=(p@normal)/(w@normal)
        ids=np.flatnonzero((t>0)&np.isfinite(t)&(t<distance.max(axis=0)))
        if not ids.size:continue
        a,d=(np.linalg.pinv(np.stack([u,v],1))@(w[ids]*t[ids,None]-p).T)
        r=np.hypot(a,d)
        keep=(r<=1)&(r>=.5*b['inner'])
        ids=ids[keep];r=r[keep];angle=np.arctan2(d[keep],a[keep])
        for q,k in enumerate(names):
            radius=r
            if q:
                sides=m.segments(u,v,-CASES[k][0]*1e-6) if CASES[k][0]<0 else int(k)
                radius=r*np.cos(np.mod(angle,2*np.pi/sides)-np.pi/sides)/np.cos(np.pi/sides)
            hit=ids[(radius<=1)&(radius>=b['inner'])&(t[ids]<distance[q,ids])]
            distance[q,hit]=t[hit];owner[q,hit]=i
    print('independent first-owner differences',frame,n,dict(zip(names,np.sum(owner!=owner[0],axis=1).tolist())))

def captures(t,query=False):
    for k in CASES:
        world(t,k,t/('pic-'+k),2,(0,1),query=query)
    if not query:godot(t,t/'pic-godot',True)

def display(r):
    x=np.maximum(r*1.65,0)**1.24
    return np.rint(255*(x/(.74+x))**(1/2.2)).astype('i2')

def rms(e):return np.sqrt(np.mean(np.square(e,dtype='f4'),dtype='f8'))

def score(t,plate=None,external=None):
    external=external or t
    refs=[[np.load(external/'reference'/f'{i}-{seed}.npy') for seed in (2031,2032)] for i in (0,1)]
    ref=np.stack([display(.5*(a+b)) for a,b in refs])
    noise=np.stack([.5*(display(a)-display(b)) for a,b in refs])
    del refs
    def metrics(e):
        tiles=np.sqrt(np.mean(np.square(e.reshape(2,18,120,32,120,3),dtype='f4'),axis=(2,4,5)))
        # Fixed central solar dial and water regions at native scale.
        return np.round([rms(e),rms(e[1]-e[0]),tiles.max(),rms(e[:,770:1130,1450:2100]),rms(e[:,1670:])],3)
    print('space/change/worst 120/dial/pool',metrics(noise))
    def pair(k):
        return np.stack([np.array(Image.open((external if k=='godot' else t)/('pic-'+k)/f'{i:06d}.png').convert('RGB'),dtype='i2') for i in (0,1)])
    base=pair('sector')
    examples={'Cycles':ref[0]}
    for k in [*CASES,'godot']:
        x=pair(k)
        print(k,'physical',metrics(x-ref),'vs sector',metrics(x-base),'pixels >16',np.sum(np.abs(x-base).max(axis=-1)>16))
        e=x-base
        for label,delta in [('space',e),('change',np.diff(e,axis=0))]:
            tiles=np.sqrt(np.mean(np.square(delta.reshape(-1,18,120,32,120,3),dtype='f4'),axis=(2,4,5)))
            large=np.mean(np.abs(delta).max(axis=-1)>16)
            print(k,label,'fraction >16',round(large,7),'worst tile',round(float(tiles.max()),3),
                  'passes image screen',large<=.001 and tiles.max()<=3)
        if k in ('sector','32','adaptive','godot'):examples[k]=x[0]
    if plate:
        out=Image.new('RGB',(5*292,3*292+44),'#18202a')
        pen=ImageDraw.Draw(out)
        for col,(k,label) in enumerate(zip(['Cycles','godot','32','adaptive','sector'],
                ['Cycles / 16 spp','Godot / adaptive','World / 32','World / adaptive','World / continuous'])):
            pen.text((12+col*292,11),label,fill='white',font_size=20)
            for row,(u,v) in enumerate([(1550,855),(2140,640),(1650,1720)]):
                crop=examples[k][v:v+280,u:u+280]
                out.paste(Image.fromarray(crop.astype('u1')),(6+col*292,42+row*292))
        out.save(plate)

def diagnose(t):
    # Isolate one suspected failure by changing only the secondary rejection cap.
    with tempfile.TemporaryDirectory(dir=t) as q:
        d=Path(q)
        shutil.copytree(t/'build',d/'build')
        p=d/'build/world.metal'
        src=p.read_text()
        if src.count('layer<63 &&')!=1:raise ValueError('review landing cap')
        p.write_text(src.replace('layer<63 &&','layer<511 &&'))
        def image(path):return np.array(Image.open(path/'000000.png').convert('RGB'),dtype='i2')
        target=image(t/'pic-sector')
        for k in ('quad','sector','tight'):
            world(d,k,d/k,1,[0],scene=t/k)
            a=image(t/('pic-'+k));b=image(d/k)
            changed=np.max(np.abs(a-b),axis=2)
            y,x=np.unravel_index(changed.argmax(),changed.shape)
            print('cap',k,'changed',np.sum(changed>0),'peak',x,y,a[y,x],b[y,x],target[y,x],
                  'RMS vs sector before/after',rms(a-target),rms(b-target))

def movie(t,out):
    # Render alternate original poses, encode native 4K at 30 fps, delete the images.
    d=t/'movie'
    d.mkdir()
    for p in (t/'sector').iterdir():
        if p.name!='frames.json':shutil.copy2(p,d/p.name)
    (d/'frames.json').write_text(json.dumps([m.pose(i) for i in range(0,240,2)]))
    args=['ffmpeg','-v','error','-f','image2pipe','-framerate','30','-vcodec','png','-i','-',
          '-vf','scale=out_color_matrix=bt709','-colorspace','bt709','-color_primaries','bt709',
          '-color_trc','bt709','-pix_fmt','yuv420p','-c:v','libx264','-preset','fast',
          '-crf','20','-maxrate','26M','-bufsize','32M','-movflags','+faststart','-n',out]
    with subprocess.Popen(args,stdin=subprocess.PIPE) as encoder:
        for i in range(0,120,8):
            with tempfile.TemporaryDirectory(dir=t) as q:
                images=Path(q)/'frames'
                world(t,'sector',images,8,extra=['--start',str(i),'--capture'],scene=d,query=True)
                for j in range(i,i+8):
                    encoder.stdin.write((images/f'{j:06d}.png').read_bytes())
        encoder.stdin.close()
        if encoder.wait():raise RuntimeError('encoding failed')

def go(t,a):
    if a.play or a.window_check:
        run.build(t/'build')
        m.make(t/'sector')
        world(t,'sector',t/'play',3 if a.window_check else 2147483647,
              query=True,extra=['--exercise'] if a.window_check else ['--window'])
        return
    setup(t);times(t);captures(t);cycles(t)
    ownership(0);ownership(1);diagnose(t)
    score(t)
    external=t
    t=external/'candidates'
    run.build(t/'build')
    if run.files(t/'build')!=run.files(external/'build'):raise ValueError('engine changed')
    for k in CASES:shutil.move(external/k,t/k)
    times(t,query=True)
    captures(t,query=True)
    for k in CASES:
        def first(d):
            return np.asarray(Image.open(d/('pic-'+k)/'000000.png').convert('RGB'))
        print('first-pose sentinel old/new',k,first(external)[634,1778],first(t)[634,1778])
    score(t,a.media/'meridian-comparison.png' if a.media else None,external)
    import selective
    selective.compare(t)
    if a.media:
        shutil.copy2(t/'pic-sector/000000.png',a.media/'meridian.png')
        movie(t,a.media/'meridian.mp4')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--play',action='store_true')
    p.add_argument('--window-check',action='store_true')
    p.add_argument('--media',type=Path,help='new output directory')
    a=p.parse_args()
    if os.environ.get('MERIDIAN_WORKER')=='1':
        go(Path(os.environ['ASPECT_SCRATCH']),a)
        return 0
    if a.media:
        a.media.mkdir(exist_ok=False)
        a.media=a.media.resolve()
    os.environ['MERIDIAN_WORKER']='1'
    args=['--window-check'] if a.window_check else ['--play'] if a.play else []
    if a.media:args+=['--media',str(a.media)]
    return scratch.managed(lambda t:scratch.execute([sys.executable,'-B',str(Path(__file__).resolve()),*args],t))
if __name__=='__main__':sys.exit(main())
