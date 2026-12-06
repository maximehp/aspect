"""Compare the two interactive candidates in opposite orders on identical poses."""
import argparse,csv,hashlib,json,subprocess,tempfile
from pathlib import Path
import os,sys
import numpy as np
from PIL import Image
root=Path(__file__).resolve().parent
engine=Path(os.environ.get('ASPECT_ENGINE',root/'engine/world')).resolve()
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('scene',type=Path)
p.add_argument('--reference',action='store_true',help='generate a fresh woodland CPU comparison')
p.add_argument('--draws',type=Path,help='reuse temporary authenticated woodland CPU draws')
args=p.parse_args()
scene=args.scene.resolve()
common=['--reflect','--normals','--glass']
modes={'faces':common,'traced':common+['--layered','--ray-donors']}
def run(out,k,capture):
    cmd=[engine,'--legacy-packet','--scene',scene,'--out',out,'--count','16',*modes[k]]
    if capture:cmd+=['--save-frame','0','--save-frame','1']
    subprocess.run(cmd,check=True,stdout=subprocess.DEVNULL)
    rows=list(csv.DictReader((out/'frames.csv').open()))
    assert [int(r['frame']) for r in rows]==list(range(16))
    gaps=np.diff([float(r['done_us']) for r in rows[3:]])/1000
    return dict(ms=float(gaps.mean()),worst=float(gaps.max()),late=int((gaps>25/6).sum()),
        gpu_ms=float(np.mean([float(r['gpu_ms']) for r in rows[4:]])),
        first_ms=float(rows[0]['done_us'])/1000,metal=max(int(r['allocated_bytes']) for r in rows))
def rgb(path):
    with Image.open(path) as im:
        assert im.size==(3840,2160)
        return np.asarray(im.convert('RGB'),dtype=np.int16)
def rms(d):return float(np.sqrt(np.mean(np.square(d,dtype=np.int32))))
with tempfile.TemporaryDirectory() as t:
    tmp=Path(t)
    source=sorted(p for p in engine.parent.iterdir() if p.suffix in ('.h','.metal','.mm','.sh'))
    report=dict(options=modes,source=hashlib.sha256(b''.join(p.read_bytes() for p in source)).hexdigest(),
        binary=hashlib.sha256(engine.read_bytes()).hexdigest(),packet=hashlib.sha256(scene.read_bytes()).hexdigest(),
        poses=hashlib.sha256(json.dumps(json.loads((scene.parent/'frames.json').read_text())[:16],sort_keys=True).encode()).hexdigest())
    report['rates']=[dict(mode=k,**run(tmp/str(i),k,False)) for i,k in enumerate(['faces','traced','traced','faces'])]
    for k in modes:run(tmp/k,k,True)
    a,b=[rgb(tmp/'faces'/f'{i:06}.png')-rgb(tmp/'traced'/f'{i:06}.png') for i in [0,1]]
    report['disagreement']=dict(spatial=[rms(a),rms(b)],change=rms(a-b),peak=int(max(np.abs(a).max(),np.abs(b).max())))
    if args.reference or args.draws:
        sys.path.insert(0,str(root/'workloads'))
        import compare
        ref=compare.reference
        draws=args.draws or tmp/'draws'
        if not args.draws:
            # Blender progress belongs on stderr so stdout remains a JSON receipt.
            with (tmp/'generate.py').open('w') as f:f.write(ref.adapter())
            subprocess.run([os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),
                '-b','-t','8','--factory-startup','--python-exit-code','1','-P',tmp/'generate.py','--',
                scene.parent,draws,'--indices','0','1','--samples','4','--cpu'],check=True,stdout=sys.stderr)
        refs,events=ref.codes(draws,0,ref.inputs(scene.parent),hashlib.sha256(ref.adapter().encode()).hexdigest(),4)
        report['input_hashes']=events[0]['inputs']
        report['reference_hashes']=[ref.digest(x) for x in refs]
        def score(x,y):
            delta=x.astype(np.int16)-y
            return dict(spatial=rms(delta),change=rms(delta[1]-delta[0]),peak=int(np.abs(delta).max()))
        report['seed_difference']=score(refs[1],refs[2])
        for k in modes:
            x=np.stack([rgb(tmp/k/f'{i:06}.png') for i in range(2)])
            report[k]=[score(x,y) for y in refs]
    print(json.dumps(report,indent=2))
