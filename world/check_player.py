"""Small native replay. Run once per case with exclusive device access."""
import argparse,csv,hashlib,json,subprocess,tempfile
from pathlib import Path
import os
import numpy as np
from PIL import Image
root=Path(__file__).resolve().parent
engine=Path(os.environ.get('ASPECT_ENGINE',root/'engine/world')).resolve()
p=argparse.ArgumentParser()
p.add_argument('case',choices=['first','second','fixture'])
p.add_argument('--media',type=Path)
p.add_argument('--recommended',action='store_true',help='use current launcher defaults')
p.add_argument('--differences',type=Path,help='optional 8x absolute spatial and temporal ablation deltas')
args=p.parse_args()
def call(*argv):subprocess.run(argv,check=True,stdout=subprocess.DEVNULL)
def pixels(path):
    with Image.open(path) as im:
        assert im.size==(3840,2160)
        return np.asarray(im.convert('RGB'))
def digest(a):return hashlib.sha256(a.tobytes()).hexdigest()
with tempfile.TemporaryDirectory() as folder:
    tmp=Path(folder)
    src=root.parent/'benchmarks/aspect-world/assets'/args.case
    if args.case=='fixture':
        import sys
        src=tmp/'fixture'
        call(sys.executable,root/'workloads/garden.py','fixture',src)
    options=(root/'default.args').read_text().split() if args.recommended else '--legacy-packet --near --normals --glass --rough 4'.split()
    sources=sorted(p for p in engine.parent.iterdir() if p.suffix in ('.h','.metal','.mm','.sh'))
    report=dict(case=args.case,options=options,source=hashlib.sha256(b''.join(p.read_bytes() for p in sources)).hexdigest())
    def run(name,start,count,flags=options):
        out=tmp/name
        call(engine,'--scene',src/'scene.json','--out',out,'--start',str(start),'--count',str(count),'--capture',*flags)
        return out
    for i in [0,31]:
        seq=run('pair'+str(i),i,2)
        rows=list(csv.DictReader((seq/'frames.csv').open()))
        files=sorted(seq.glob('*.png'))
        assert len(rows)==len(files)==2
        for k,f in enumerate(files):
            cold=run('cold'+str(i+k),i+k,1)
            a=pixels(f);b=pixels(next(cold.glob('*.png')))
            diff=np.abs(a.astype(np.int16)-b)
            row=rows[k]
            report[str(i+k)]=dict(rgb=digest(a),cold=digest(b),changed=int(diff.any(2).sum()),maximum=int(diff.max()),
                gpu_ms=float(row['gpu_ms']),wall_ms=round((float(row['done_us'])-float(row['begin_us']))/1000,4),
                allocated=int(row['allocated_bytes']))
    if args.case=='fixture':
        for flag in ['--normals','--glass']:
            other=run(flag,0,2,[x for x in options if x!=flag])
            b=pixels(other/'000000.png')
            a=pixels(sorted((tmp/'pair0').glob('*.png'))[0])
            report[flag]=dict(changed=int((a!=b).any(2).sum()),maximum=int(np.abs(a.astype(np.int16)-b).max()))
            if args.differences:
                args.differences.mkdir(parents=True,exist_ok=True)
                delta=a.astype(np.int16)-b
                later=pixels(tmp/'pair0/000001.png').astype(np.int16)-pixels(other/'000001.png')
                for name,x in [('spatial',delta),('temporal',later-delta)]:
                    Image.fromarray(np.minimum(255,8*np.abs(x)).astype('uint8')).save(args.differences/(flag[2:]+'-'+name+'.png'))
    if args.media:
        args.media.mkdir(parents=True,exist_ok=True)
        clip=run('clip',0,24)
        frames=sorted(clip.glob('*.png'))
        assert len(frames)==24
        pixels0=pixels(frames[0])
        Image.fromarray(pixels0).save(args.media/'still.png')
        movie=args.media/'motion.mkv'
        call('ffmpeg','-loglevel','error','-n','-framerate','24','-i',clip/'%06d.png','-c:v','libx264rgb','-crf','0','-preset','fast',movie)
        with subprocess.Popen(['ffmpeg','-loglevel','error','-i',movie,'-f','rawvideo','-pix_fmt','rgb24','-'],stdout=subprocess.PIPE) as proc:
            for f in frames:assert proc.stdout.read(pixels0.nbytes)==pixels(f).tobytes()
            assert not proc.stdout.read(1) and proc.wait()==0
        report['losslessFrames']=len(frames)
    print(json.dumps(report,indent=2))
