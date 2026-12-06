"""Build in scratch. Keep summaries and optional film only."""
import argparse,csv,hashlib,json,os,re,shutil,sys
from pathlib import Path
import numpy as np
from PIL import Image
import foundry as f
import study as g

MODES=(*f.CASES,'adaptiveQuery','fineQuery')
N=64
def render(t,k,out,n,keep=(),extra=()):
    return g.world(t,k.removesuffix('Query'),out,n,keep,extra,query=k not in ('adaptive','fine','refined'))

def times(t):
    print(g.run.power())
    print(hashlib.sha256(json.dumps(g.run.files(t/'build'),sort_keys=True).encode()).hexdigest())
    rates={k:[] for k in MODES}
    for j in range(2):
        for k in (*MODES,'godot')[::1-2*j]:
            out=t/f'time-{k}-{j}'
            if k=='godot':
                print(k,g.godot(t,out)['timing'],flush=True)
                continue
            log=render(t,k,out,N)
            get=lambda key:float(re.search(r'\b'+key+r'=(\d+(?:\.\d+)?)',log)[1])
            rows=list(csv.DictReader((out/'frames.csv').open()))
            assert [int(r['frame']) for r in rows]==list(range(N))
            col=lambda key:np.array([float(r[key]) for r in rows])
            dt=np.diff([col('begin_us')[0],*col('done_us')])/1000
            rates[k].extend(dt)
            print(k,j,'mean init launch gpu update tris metal rss',dt.mean(),get('init_us')/1000,col('done_us')[0]/1000,
                  col('gpu_ms').mean(),(col('updated_us')-col('begin_us')).mean()/1000,get('triangles'),col('allocated_bytes').max(),get('maxrss_bytes'),flush=True)
    for k,x in rates.items():
        print(k,np.mean(x),1000/np.mean(x),np.quantile(x,[.95,.99,1],method='inverted_cdf'),sum(np.array(x)>25/6))
    print(g.run.power())

def o1(t):
    # Recheck the main comparison with the new practical material baseline.
    for j in range(2):
        for k in ('sector','splitManual','split','adaptive')[::1-2*j]:
            out=t/f'o1-{j}-{k}'
            log=render(t,k,out,N,extra=('--optical-effort','1'))
            rows=list(csv.DictReader((out/'frames.csv').open()))
            x=np.diff([float(rows[0]['begin_us']),*[float(r['done_us']) for r in rows]])/1000
            print('O1',k,j,x.mean(),1000/x.mean(),np.quantile(x,[.95,.99,1],method='inverted_cdf'),
                  json.loads((out/'optical.json').read_text())['admitted_draws'],flush=True)

def capture(t):
    for k in MODES:render(t,k,t/('pic-'+k),2,(0,1))
    g.godot(t,t/'pic-godot',True)
    g.cycles(t)

def score(t):
    refs=[[np.load(t/'reference'/f'{i}-{seed}.npy') for seed in (2031,2032)] for i in (0,1)]
    ref=np.stack([g.display(.5*(a+b)) for a,b in refs])
    noise=np.stack([.5*(g.display(a)-g.display(b)) for a,b in refs])
    del refs
    def pair(k):
        return np.stack([np.array(Image.open(t/('pic-'+k)/f'{i:06d}.png').convert('RGB'),dtype='i2') for i in (0,1)])
    def metrics(e):
        vals=[]
        for delta in (e,np.diff(e,axis=0)):
            tiles=np.sqrt(np.mean(np.square(delta.reshape(-1,18,120,32,120,3),dtype='f4'),axis=(2,4,5)))
            vals.extend([g.rms(delta),tiles.max(),100*np.mean(np.abs(delta).max(axis=-1)>16)])
        return np.round(vals,4)
    base=pair('sector')
    print('noise',metrics(noise))
    for k in (*MODES,'godot'):
        x=pair(k)
        print(k,'physical',metrics(x-ref),'vs sector',metrics(x-base))
    for a,b in [('split','splitManual'),('sector','native'),('adaptive','refined'),('adaptive','adaptiveQuery')]:
        print(a,b,metrics(pair(a)-pair(b)))

def check_o1(t):
    for k in ('sector','splitManual','split','adaptive'):
        render(t,k,t/('o1pic-'+k),2,(0,1),('--optical-effort','1'))
    def pair(path):
        return np.stack([np.asarray(Image.open(path/f'{i:06d}.png').convert('RGB'),dtype='i2') for i in range(2)])
    for k in ('sector','splitManual','split','adaptive'):
        e=pair(t/('o1pic-'+k))-pair(t/('pic-'+k))
        print('O1 vs ordinary',k,np.any(e,axis=-1).sum(),abs(e).max(),abs(np.diff(e,axis=0)).max())
    e=pair(t/'o1pic-split')-pair(t/'o1pic-splitManual')
    print('O1 fixed geometry',np.any(e,axis=-1).sum(),abs(e).max(),abs(np.diff(e,axis=0)).max())

def motion(t):
    # Additional adjacent pairs spread over the loop. Keep exact history
    # within each short run, starting cold at the selected pair.
    for i in (12,42,72,102,132,162,192,222):
        images=[]
        for k in ('split','splitManual'):
            import tempfile
            with tempfile.TemporaryDirectory(dir=t) as d:
                out=Path(d)/'pair'
                render(t,k,out,2,(i,i+1),('--start',str(i)))
                images.append(np.stack([np.asarray(Image.open(out/f'{j:06d}.png').convert('RGB'),dtype='i2')
                                        for j in (i,i+1)]))
        e=images[0]-images[1]
        print('motion',i,np.any(e,axis=-1).sum(),abs(e).max(),abs(np.diff(e,axis=0)).max(),flush=True)

def main(t,a):
    g.run.build(t/'build')
    assets=t/'textures'
    assets.mkdir()
    f.m.finishes(assets)
    if a.play or a.window_check:
        f.make(t/a.mode,a.mode,assets)
        render(t,a.mode,t/'show',3 if a.window_check else 2147483647,extra=['--exercise'] if a.window_check else ['--window'])
        return
    for k in f.CASES:f.make(t/k,k,assets)
    times(t);o1(t);capture(t);score(t);check_o1(t);motion(t)
    if a.media:
        a.media.mkdir(exist_ok=False)
        media(t,a.media)

def media(t,out):
    # The common film exporter reads 'sector'. Stage only the chosen packet.
    d=t/'export'
    d.mkdir()
    (d/'build').symlink_to(t/'build',target_is_directory=True)
    (d/'sector').symlink_to(t/'split',target_is_directory=True)
    Image.open(t/'pic-split/000000.png').convert('RGB').save(out/'foundry.jpg',quality=97,subsampling=0)
    g.movie(d,out/'foundry.mp4')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--play',action='store_true')
    p.add_argument('--window-check',action='store_true')
    p.add_argument('--mode',choices=f.CASES,default='split')
    p.add_argument('--media',type=Path)
    a=p.parse_args()
    if os.environ.get('FOUNDRY_WORKER')=='1':
        main(Path(os.environ['ASPECT_SCRATCH']),a)
    else:
        os.environ['FOUNDRY_WORKER']='1'
        if a.media:a.media=a.media.resolve()
        args=['--mode',a.mode]+(['--window-check'] if a.window_check else ['--play'] if a.play else [])
        if a.media:args+=['--media',str(a.media)]
        sys.exit(g.scratch.managed(lambda t:g.scratch.execute([sys.executable,'-B',str(Path(__file__).resolve()),*args],t)))
