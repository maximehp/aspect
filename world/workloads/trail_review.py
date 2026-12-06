"""Measure or capture a generated forest packet with the same integrated player."""
import argparse, json, sys, tempfile
from pathlib import Path
sys.dont_write_bytecode=True
from PIL import Image
import compare, sweep

FLAGS='--reflect --normals --glass --layered --ray-donors --shadow-size 1024'.split()

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('action',choices=['rates','still','movie'])
    ap.add_argument('scene',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--engine',type=Path,default=sweep.HERE.parent/'engine/world')
    a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    exe=a.engine.resolve()
    identity=sweep.engine_id(exe)
    result=dict(engine=identity,inputs=sweep.inputs(a.scene),flags=FLAGS)
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)
        if a.action=='movie':
            result['movie']=compare.movie(exe,a.scene,a.out/'forest.mp4',root,FLAGS,crf=25)
        elif a.action=='still':
            sweep.run(exe,a.scene,root/'read','faces',2,True,FLAGS)
            Image.fromarray(sweep.rgb(root/'read/000000.png')).save(a.out/'forest.png')
        else:
            result['timing']=sweep.run(exe,a.scene,root/'rates','faces',48,False,FLAGS)
            result['timing']['mode']='forest display'
    if sweep.engine_id(exe)!=identity:
        raise ValueError('engine changed')
    if a.action!='still':
        with (a.out/('forest-'+a.action+'.json')).open('x') as f:
            json.dump(result,f,indent=1,allow_nan=False)
            f.write('\n')

if __name__=='__main__':
    main()
