"""Export a requested short native World hard-ray sequence in one launch."""
import argparse,shutil,sys
from pathlib import Path
sys.dont_write_bytecode=True
import execution as x
from execution import p,need,scratch
def main(d):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('scene',choices=['second','town','sponza'])
    parser.add_argument('output',type=Path,help='new directory for requested native PNGs')
    parser.add_argument('--packet',type=Path)
    parser.add_argument('--mode',default='L256',choices=['L256','P256','g256','X256','_256','o256','O256','u256','v256'])
    parser.add_argument('--frames',type=int,default=4)
    a=parser.parse_args()
    a.radius=1
    need(not a.output.exists() and a.output.parent.is_dir(),'specify a new directory under an existing parent')
    x.install()
    p.install()
    track,_=p.prepare(d,a,[a.mode])
    need(0<a.frames<=len(track),'requested prefix outside track')
    images=p.run.invoke(p.exe(d,a.mode),d/'sphere',a.mode,a.frames,0,d/'out',list(range(a.frames)),frames=d/'track.json',paths_only=True)
    a.output.mkdir()
    try:
        for i,pose in enumerate(track[:a.frames]):
            shutil.copyfile(images[i],a.output/f'{pose:06d}.png')
    except BaseException:
        shutil.rmtree(a.output)
        raise
    print('Native state images in',a.output)
if __name__=='__main__':raise SystemExit(scratch.managed(main))
