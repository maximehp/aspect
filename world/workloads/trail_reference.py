"""Two native CPU Cycles draws per trail pose. Keep scores and one diagnostic crop."""
import argparse, hashlib, json, sys, tempfile
from pathlib import Path
sys.dont_write_bytecode=True
import numpy as np
from PIL import Image
import compare, sweep, trail_review
from compare import reference

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('scene',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--engine',type=Path,default=sweep.HERE.parent/'engine/world')
    a=ap.parse_args()
    exe=a.engine.resolve()
    identity=sweep.engine_id(exe)
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)
        sweep.run(exe,a.scene,root/'read','faces',2,True,trail_review.FLAGS)
        x=np.stack([sweep.rgb(root/'read'/f'{i:06d}.png') for i in range(2)])
        if identity!=sweep.engine_id(exe):
            raise ValueError('engine changed')
        compare.draw(a.scene,root/'draws')
        src=hashlib.sha256(reference.adapter().encode()).hexdigest()
        refs,events=reference.codes(root/'draws',0,reference.inputs(a.scene),src,4)
        result=dict(engine=identity,events=events,flags=trail_review.FLAGS,
                    rgb_sha256=[hashlib.sha256(y).hexdigest() for y in x],
                    mean=sweep.diff(x,refs[0]),seeds=[sweep.diff(x,y) for y in refs[1:]],
                    seed_difference=sweep.diff(refs[1],refs[2]))
        e=x.astype('int16')-refs[0]
        result['pose0_mean_signed_rgb']=e[0].mean(axis=(0,1)).tolist()
        panels=[x[0],refs[0,0],np.clip(128+4*e[0],0,255),np.clip(128+4*(e[1]-e[0]),0,255)]
        crops=[p[760:1400,1440:2400].astype('uint8') for p in panels]
        Image.fromarray(np.vstack([np.hstack(crops[:2]),np.hstack(crops[2:])])).save(a.out/'forest-errors.png')
        with (a.out/'forest-quality.json').open('x') as f:
            json.dump(result,f,indent=1,allow_nan=False)
            f.write('\n')

if __name__=='__main__':
    main()
