"""Short native completion trials. Keep aggregates, never archive frame stores."""
import argparse, csv, hashlib, json, os, platform, re, subprocess, sys, tempfile, time
from pathlib import Path
sys.dont_write_bytecode=True
import numpy as np
import PIL
from PIL import Image, ImageDraw
import garden

HERE=Path(__file__).resolve().parent
COMMON='--reflect --rough 4 --normals --glass --shadow-size 256'.split()
MODES=dict(faces=[], layered=['--layered'], rays=['--ray-direct','--ray-donors'],
           direct=['--bypass'], probes=['--probes'], gather=['--gather'])
COUNT=16

def inputs(scene):
    return {p.name:garden.digest(p) for p in sorted(scene.iterdir()) if p.is_file()}

def engine_id(exe):
    return {p.name:garden.digest(p) for p in sorted(exe.parent.iterdir())
            if p.suffix in ('.h','.metal','.mm') or p==exe or p.name=='build.sh'}

def run(exe,scene,out,mode,n,capture=False,flags=None):
    cmd=[exe,'--legacy-packet','--scene',scene/'scene.json','--out',out,'--count',str(n),*(COMMON+MODES[mode] if flags is None else flags)]
    if capture:
        cmd.append('--capture')
    log=subprocess.check_output(cmd,text=True)
    rows=list(csv.DictReader((out/'frames.csv').open()))
    if [int(r['frame']) for r in rows]!=list(range(n)):
        raise ValueError('incomplete run')
    def col(k):
        return np.array([float(r[k]) for r in rows])
    d,b=col('done_us'),col('begin_us')
    t=np.diff(np.r_[b[0],d])/1000
    gpu=col('gpu_ms')
    if not np.all((d>b)&(gpu>0)) or not np.all(b[1:]>=d[:-1]):
        raise ValueError('clock')
    def stats(x):
        return dict(mean=x.mean(),median=np.median(x),p95=np.percentile(x,95),peak=x.max())
    def number(k):
        return float(re.search(r'\b'+k+r'=([\d.]+)',log)[1])
    return dict(mode=mode,n=n,first_ms=t[0],after_first_ms=t[1:].mean(),gap_ms=stats(t),
                late=int((t>25/6).sum()),gpu_ms=stats(gpu),outside_gpu_ms=(t-gpu).mean(),
                host_to_submit_ms=((col('submitted_us')-b)/1000).mean(),init_ms=number('init_us')/1000,
                allocated_peak=int(col('allocated_bytes').max()),rss_peak=int(number('maxrss_bytes')),
                draws=stats(col('draws')),submitted_triangles=stats(col('triangles')),
                device=next(s for s in log.splitlines() if s.startswith('device=')))

def rgb(p):
    with Image.open(p) as im:
        if im.size!=(3840,2160):
            raise ValueError('non-native store')
        return np.asarray(im.convert('RGB'))

def rms(x):
    return float(np.sqrt(np.mean(np.square(x,dtype=np.float32),dtype=np.float64)))

def diff(x,y):
    e=x.astype('int16')-y
    return dict(rgb=rms(e),delta=rms(e[1]-e[0]),peak=int(np.abs(e).max()),
                changed=[int(np.any(f!=0,axis=-1).sum()) for f in e])

def overlap(scene):
    # Union of each fin's six projected faces before any occlusion, frame zero.
    s=json.loads((scene/'scene.json').read_text())
    f=json.loads((scene/'frames.json').read_text())[0]
    v=np.memmap(scene/'vertices.bin','<f4','r').reshape(-1,8)
    ix=np.memmap(scene/'indices.bin','<u4','r')
    coverage=np.zeros((2160,3840),np.uint8)
    for d in s['draws']:
        if d['object'] or s['materials'][d['material']]['name'] not in ('silver','brushed copper'):
            continue
        q=v[ix[d['first']:d['first']+d['count']],:3]-f['eye']
        depth=q@f['forward']
        def proj(k):
            return (q@f[k])/(depth*np.dot(f[k],f[k]))
        xy=np.column_stack((1920*(1+proj('right')),1080*(1-proj('up'))))
        im=Image.new('L',(3840,2160))
        draw=ImageDraw.Draw(im)
        for tri in xy.reshape(-1,3,2):
            draw.polygon(list(map(tuple,tri)),fill=1)
        coverage+=np.asarray(im)
    return dict(union=int((coverage>0).sum()),multiple=int((coverage>1).sum()),peak=int(coverage.max()))

def trial(a):
    exe=a.engine.resolve()
    case=a.case
    modes=['faces','layered','rays']+(['direct','probes','gather'] if case=='base' and not a.jump else [])
    identity=engine_id(exe)
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        scene=root/'scene'
        garden.build(scene,case,a.cache,COUNT,a.jump)
        report=dict(case=case,jump=a.jump,parameters=garden.CASES[case],engine=identity,
                    python=platform.python_version(),numpy=np.__version__,pillow=PIL.__version__,
                    inputs=inputs(scene),overlap=overlap(scene),common=COMMON,options=MODES,rows=[])
        if a.stores:
            for mode in modes:
                print(case,mode,flush=True)
                report['rows'].append(dict(mode=mode))
            for row in report['rows']:
                mode=row['mode']
                out=root/(mode+'-read')
                run(exe,scene,out,mode,2,True)
                pair=np.stack([rgb(out/f'{i:06d}.png') for i in range(2)])
                row['rgb_sha256']=[hashlib.sha256(x).hexdigest() for x in pair]
                if mode=='faces':
                    control=pair
                row['vs_faces']=diff(pair,control)
                row['motion_rms']=rms(pair[1].astype('int16')-pair[0])
        else:
            for mode in modes:
                print(case,mode,flush=True)
                report['rows'].append(run(exe,scene,root/mode,mode,COUNT))
        if engine_id(exe)!=identity:
            raise ValueError('engine changed during trial')
        with a.out.open('x') as f:
            json.dump(report,f,indent=1,allow_nan=False)
            f.write('\n')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('case',choices=garden.CASES)
    ap.add_argument('cache',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--engine',type=Path,default=Path(os.environ.get('ASPECT_TRIAL_ENGINE',HERE.parent/'engine/world')))
    ap.add_argument('--jump',action='store_true')
    ap.add_argument('--stores',action='store_true',help='separate two-frame pixel checks instead of timing')
    trial(ap.parse_args())
