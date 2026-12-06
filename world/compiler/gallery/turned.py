"""Compare native radial intervals with meshes of the same constructive profile."""
import argparse,csv,hashlib,json,os,re,shutil,sys,tempfile,time
from pathlib import Path
import numpy as np
from PIL import Image
import foundry as f
import radial
import study as g

# Replace only the 40 bead and six dome authoring primitives. The
# conventional backend lowers the same spheroids with bounded chord sag.
def assemblies(error):
    for index,(tree,*rest) in enumerate(f.assemblies()):
        dome=36<=index<48 and index%2==1
        bead=index>=49
        shape=None
        if dome or bead:
            r,h=(.143,.145) if dome else (.036,.062)
            shape=[0,r,h,float(dome)]
            a=np.pi*(.5 if dome else 1.)
            n=max(4,int(np.ceil(a/(2*np.arccos(1-error/max(r,h))))))
            if not dome:n+=n%2
            angle=np.linspace(np.pi/2-a,np.pi/2,n+1)
            radii=r*np.cos(angle);radii[-1]=0
            if not dome:radii[0]=0
            tree=radial.profile(np.stack([h*np.sin(angle),radii],axis=1))
        yield tree,*rest,shape

def native(d,assets,exact=True,group=False):
    d.mkdir()
    for path in assets.glob('*.png'):shutil.copy(path,d/path.name)
    (d/'frames.json').write_text(json.dumps([f.m.pose(i) for i in range(240)]))
    start=time.perf_counter()
    s=f.m.observatory()
    for b in s['ellipses']:b['interiorSides']=32
    plans={}
    s['turns']=[]
    for tree,p,u,v,mat,obj,shape in assemblies(.00035):
        if repr(tree) not in plans:
            plans[repr(tree)]=[list(map(float,b)) for b in radial.boundary(list(radial.slabs(tree)))
                if max(b[1],b[3])>0 and b[:2]!=b[2:]]
        surface=dict(spheroids=[shape]) if exact and shape else dict(bands=plans[repr(tree)])
        placement=dict(center=list(p),u=list(u),v=list(v),material=mat,object=obj)
        if group and 'bands' in surface:
            # Consecutive height ranges share one box and original planar UV scale.
            bands=sorted(surface['bands'],key=lambda b:b[0]+b[2])
            radius=max(max(b[1],b[3]) for b in bands)
            for j in range(0,len(bands),8):
                s['turns'].append(dict(**placement,bands=bands[j:j+8],uvRadius=radius))
        else:s['turns'].append(dict(**placement,**surface))
    path=d/'scene.json'
    path.write_text(json.dumps(s,separators=(',',':')))
    print('native construction ms',1000*(time.perf_counter()-start),'packet bytes',path.stat().st_size,
          'prototypes',len(plans),'solids',len(s['turns']),'bands',sum(len(t.get('bands',[]))+len(t.get('spheroids',[])) for t in s['turns']),flush=True)

def render(t,k,out,n,keep=(),extra=()):
    return g.world(t,k,out,n,keep,('--optical-effort','1',*extra),query=k!='adaptive')

CASES=('exact','grouped','linear','mesh','meshFast','tight','adaptive')
def prepare(t,k):
    assets=t/'textures'
    if not assets.exists():
        assets.mkdir()
        f.m.finishes(assets)
    if k in ('exact','grouped','linear'):return native(t/k,assets,k!='linear',k=='grouped')
    err=.00005 if k=='tight' else .00035
    f.CASES[k]=(-100 if k=='adaptive' else 0,k!='adaptive',k=='meshFast',err)
    f.make(t/k,k,assets,lambda:(item[:-1] for item in assemblies(err)))

def clocks(t):
    print('power',g.run.power(),flush=True)
    times={k:[] for k in CASES}
    for i in range(2):
        for k in (*CASES,'godot')[::1-2*i]:
            out=t/f'clock-{k}-{i}'
            if k=='godot':
                print(k,g.godot(t,out)['timing'],flush=True)
                continue
            log=render(t,k,out,64)
            rows=list(csv.DictReader((out/'frames.csv').open()))
            if [int(r['frame']) for r in rows]!=list(range(64)):raise ValueError('missing frame')
            col=lambda key:np.array([float(r[key]) for r in rows])
            dt=np.diff([col('begin_us')[0],*col('done_us')])/1000
            times[k].extend(dt)
            get=lambda key:float(re.search(r'\b'+key+r'=(\d+(?:\.\d+)?)',log)[1])
            print(k,i,'mean, init, first, gpu, update ms, tris, device, rss',dt.mean(),get('init_us')/1000,col('done_us')[0]/1000,
                  col('gpu_ms').mean(),(col('updated_us')-col('begin_us')).mean()/1000,get('triangles'),
                  col('allocated_bytes').max(),get('maxrss_bytes'),flush=True)
    for k,x in times.items():
        print(k,'mean fps p95 p99 max',np.mean(x),1000/np.mean(x),np.quantile(x,[.95,.99,1],method='inverted_cdf'),flush=True)
    print('power',g.run.power(),flush=True)

def stages(t):
    for k in ('exact','grouped','linear','mesh','meshFast'):
        out=t/f'split-{k}'
        render(t,k,out,64,extra=('--stages',))
        rows=list(csv.DictReader((out/'frames.csv').open()))[1:]
        col=lambda name:np.mean([float(r[name]) for r in rows])
        print(k,'stage clocks',*[col(x) for x in ('map_gpu_ms','return_gpu_ms','gpu_ms')],flush=True)

def score(t):
    refs=[[np.load(t/'reference'/f'{i}-{seed}.npy') for seed in (2031,2032)] for i in (0,1)]
    ref=np.stack([g.display(.5*(a+b)) for a,b in refs])
    noise=np.stack([.5*(g.display(a)-g.display(b)) for a,b in refs])
    def metrics(e):
        vals=[]
        for delta in (e,np.diff(e,axis=0)):
            tiles=np.sqrt(np.mean(np.square(delta.reshape(-1,18,120,32,120,3),dtype='f4'),axis=(2,4,5)))
            vals.extend([g.rms(delta),tiles.max(),100*np.mean(np.abs(delta).max(axis=-1)>16)])
        return np.round(vals,4)
    def pair(k):
        return np.stack([np.asarray(Image.open(t/('pic-'+k)/f'{i:06d}.png').convert('RGB'),dtype='i2') for i in range(2)])
    print('space/change each RMS, worst tile RMS and percent over 16. Noise',metrics(noise))
    base=pair('exact')
    for k in (*CASES,'godot'):
        x=pair(k)
        print(k,'physical',metrics(x-ref),'vs native',metrics(x-base))
    print('mesh-fast vs mesh',metrics(pair('meshFast')-pair('mesh')))

def capture(t):
    for k in CASES:render(t,k,t/('pic-'+k),2,(0,1))
    g.godot(t,t/'pic-godot',True)
    g.cycles(t)

def movie(t,out):
    import subprocess
    out.mkdir(exist_ok=False)
    Image.open(t/'pic-exact/000000.png').convert('RGB').save(out/'analytic-foundry.jpg',quality=90,subsampling=0)
    d=t/'film'
    shutil.copytree(t/'exact',d)
    (d/'frames.json').write_text(json.dumps([f.m.pose(i) for i in range(0,240,2)]))
    args=['ffmpeg','-v','error','-f','image2pipe','-framerate','30','-vcodec','png','-i','-',
          '-vf','scale=out_color_matrix=bt709','-colorspace','bt709','-color_primaries','bt709',
          '-color_trc','bt709','-pix_fmt','yuv420p','-c:v','libx264','-preset','fast',
          '-crf','21','-maxrate','22M','-bufsize','22M','-movflags','+faststart','-n',out/'analytic-foundry.mp4']
    with subprocess.Popen(args,stdin=subprocess.PIPE) as encoder:
        for i in range(0,120,8):
            with tempfile.TemporaryDirectory(dir=t) as q:
                images=Path(q)/'frames'
                render(t,'film',images,8,extra=['--start',str(i),'--capture'])
                for j in range(i,i+8):
                    encoder.stdin.write((images/f'{j:06d}.png').read_bytes())
        encoder.stdin.close()
        if encoder.wait():raise RuntimeError('encoding failed')

def main(t,a):
    g.run.build(t/'build')
    print('engine',hashlib.sha256(json.dumps(g.run.files(t/'build'),sort_keys=True).encode()).hexdigest())
    if a.play or a.window_check:
        prepare(t,a.mode)
        render(t,a.mode,t/'show',3 if a.window_check else 2147483647,extra=['--exercise'] if a.window_check else ['--window'])
        return
    for k in CASES:prepare(t,k)
    clocks(t)
    stages(t)
    import subprocess
    subprocess.run([sys.executable,Path(__file__).with_name("check_turns.py"),t/"build/world"],check=True)
    capture(t)
    score(t)
    if a.media:movie(t,a.media)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--play',action='store_true')
    p.add_argument('--window-check',action='store_true')
    p.add_argument('--mode',choices=CASES,default='exact')
    p.add_argument('--media',type=Path)
    a=p.parse_args()
    if os.environ.get('ANALYTIC_WORKER')=='1':
        main(Path(os.environ['ASPECT_SCRATCH']),a)
    else:
        os.environ['ANALYTIC_WORKER']='1'
        args=['--mode',a.mode]+(['--window-check'] if a.window_check else ['--play'] if a.play else [])
        if a.media:args+=['--media',str(a.media.resolve())]
        sys.exit(g.scratch.managed(lambda t:g.scratch.execute([sys.executable,'-B',str(Path(__file__).resolve()),*args],t)))
