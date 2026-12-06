"""Native Foundry. Compare the acceleration layout while holding raster fixed."""
import argparse,csv,hashlib,json,os,re,shutil,subprocess,sys
from pathlib import Path
import numpy as np
from PIL import Image

gallery=Path(__file__).resolve().parents[1]/'compiler/gallery'
sys.path.insert(0,str(gallery))
import turned as t
g=t.g
routes=('exact','leaves','grouped','adaptive')
poses=(0,1,31,32,62,63)

def prepare(root):
    g.run.build(root/'build')
    print('source',hashlib.sha256(json.dumps(g.run.files(root/'build'),sort_keys=True).encode()).hexdigest(),flush=True)
    for k in ('exact','grouped','adaptive'):
        t.prepare(root,k)
    if not np.isfinite(np.fromfile(root/'adaptive/vertices.bin','<f4')).all():
        raise ValueError('nonfinite adaptive vertices')
    for source,target in [('exact','leaves'),('grouped','combined')]:
        shutil.copytree(root/source,root/target)
        path=root/target/'scene.json'
        doc=json.loads(path.read_text())
        doc['turnLeaves']=True
        path.write_text(json.dumps(doc,separators=(',',':')))
        print(target,sum(len(b.get('bands',[]))+sum(1+int(h[3]) for h in b.get('spheroids',[])) for b in doc['turns']),flush=True)

def rows(out):
    with (out/'frames.csv').open() as f:r=list(csv.DictReader(f))
    if list(map(lambda a:int(a['frame']),r))!=list(range(64)):raise ValueError('incomplete')
    return lambda key:np.asarray([float(a[key]) for a in r])

def power():return g.run.power().splitlines()[0]

def clocks(root,external):
    data={k:[] for k in routes}
    order=routes+(('godot',) if external else ())
    for j in range(2):
        for k in order[::1-2*j]:
            p=power()
            out=root/f'clock-{k}-{j}'
            if k=='godot':
                print(p,k,g.godot(root,out)['timing'],power(),flush=True)
                continue
            log=t.render(root,k,out,64)
            val=lambda key:float(re.search(r'\b'+key+r'=([\d.]+)',log)[1])
            c=rows(out)
            dt=np.diff([c('begin_us')[0],*c('done_us')])/1000
            data[k].append(dt)
            print(p,k,'mean init ASinit GPU update ms device RSS',dt.mean(),val('init_us')/1000,
                  val('visibility_init_us')/1000 if k!='adaptive' else None,c('gpu_ms').mean(),
                  (c('updated_us')-c('begin_us')).mean()/1000,c('allocated_bytes').max(),val('maxrss_bytes'),power(),flush=True)
    for k,both in data.items():
        dt=np.concatenate(both)
        print(k,'ms FPS p95 p99',dt.mean(),1000/dt.mean(),np.quantile(dt,[.95,.99],method='inverted_cdf'))
        out=root/f'split-{k}'
        p=power()
        t.render(root,k,out,64,extra=('--stages',))
        c=rows(out)
        print(p,k,'GPU ms maps return camera',*[c(name)[1:].mean() for name in ('map_gpu_ms','return_gpu_ms','gpu_ms')],power(),flush=True)

def compare(root):
    for k in routes:
        t.render(root,k,root/f'pic-{k}',64,poses)
    def image(k,i):
        return np.asarray(Image.open(root/f'pic-{k}'/f'{i:06}.png').convert('RGB'),dtype=np.int16)
    def score(delta):
        mse=np.mean(np.square(delta.reshape(18,120,32,120,3),dtype=np.float32),axis=(1,3,4))
        return [np.sqrt(mse.mean()),np.sqrt(mse.max()),np.abs(delta).max(),np.count_nonzero(np.any(delta,axis=2))]
    for k in routes[1:]:
        a=[];b=[]
        for i in poses[::2]:
            dx=image(k,i)-image(routes[0],i)
            dy=image(k,i+1)-image(routes[0],i+1)
            a.extend((score(dx),score(dy)))
            b.append(score(dy-dx))
        print(k,'each [rms worstTile peak changed] space',a,'change',b,flush=True)
    if routes[0]=='exact':
        subprocess.run([sys.executable,'-B',gallery/'check_turns.py',root/'build/world','--leaves'],check=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--godot',action='store_true',help='refresh external timings on adaptive packet')
    parser.add_argument('--part',choices=['time','images','both'],default='both')
    parser.add_argument('--combined',action='store_true',help='pair grouped against grouped plus leaves')
    a=parser.parse_args()
    if a.combined:routes=('grouped','combined')
    if os.environ.get('SOLIDS_WORKER')=='1':
        root=Path(os.environ['ASPECT_SCRATCH'])
        prepare(root)
        if a.part!='images':clocks(root,a.godot)
        if a.part!='time':compare(root)
    else:
        os.environ['SOLIDS_WORKER']='1'
        sys.exit(g.scratch.managed(lambda root:g.scratch.execute([sys.executable,'-B',str(Path(__file__).resolve()),*sys.argv[1:]],root)))
