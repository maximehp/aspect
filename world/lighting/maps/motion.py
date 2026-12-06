"""Keep one short native clip and a synchronized spatial and change crop."""
import argparse,json,subprocess,sys
from pathlib import Path
sys.dont_write_bytecode=True
import numpy as np
import study as s

def encode(p,size):
    return subprocess.Popen(['ffmpeg','-v','error','-f','rawvideo','-pix_fmt','rgb24','-s',size,
        '-r','16','-i','-','-an','-c:v','libx264','-preset','fast','-crf','16','-pix_fmt','yuv420p',
        '-movflags','+faststart',p],stdin=subprocess.PIPE)
def main():
    p=argparse.ArgumentParser();p.add_argument('wood',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--engine',type=Path,default=s.world/'engine')
    a=p.parse_args();s.a=a
    q=s.ref.load(a.out/'images.json')
    x,y=q['wood-2-0']['rows']['trace256']['xy']
    movie=encode(a.out/'wood.mp4','3840x2160')
    crop=encode(a.out/'change.mp4','480x480')
    prev=None;stats=[];hashes=[]
    try:
        for i in range(0,16,4):
            b,t=[s.invoke(a.wood/'base',None,f'{s.common} --shadow-size 256 {s.modes[m]}',4,i,True)[0]
                 for m in ('raster','trace')]
            for r,v in zip(b,t):
                movie.stdin.write(v.tobytes());hashes.append(s.ref.digest(v))
                err=v.astype('i2')-r
                delta=err-prev if prev is not None else np.zeros_like(err)
                stats.append([s.rms(err),s.rms(delta)]);prev=err
                cut=lambda im:im[y:y+240,x:x+240]
                amp=lambda e:np.clip(128+4*cut(e),0,255).astype('u1')
                crop.stdin.write(np.vstack([np.hstack([cut(r),cut(v)]),np.hstack([amp(err),amp(delta)])]).tobytes())
    finally:
        for enc in (movie,crop):enc.stdin.close()
        if any([enc.wait() for enc in (movie,crop)]):raise RuntimeError('encode failed')
    for name,size in [('wood','3840,2160,16'),('change','480,480,16')]:
        got=subprocess.check_output(['ffprobe','-v','error','-select_streams','v:0','-count_frames',
            '-show_entries','stream=width,height,nb_read_frames','-of','csv=p=0',a.out/(name+'.mp4')],text=True)
        assert got.strip()==size
    (a.out/'motion.json').write_text(json.dumps(dict(x=x,y=y,rms=stats,traceRGB=hashes),indent=1)+'\n')
if __name__=='__main__':main()
