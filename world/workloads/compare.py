"""Independent base reference, spatial and temporal differences, and short native motion."""
import argparse, hashlib, json, os, subprocess, sys, tempfile, time
from pathlib import Path
sys.dont_write_bytecode=True
import numpy as np
from PIL import Image
import garden, sweep
sys.path.insert(0,str(sweep.HERE.parent/'benchmark'))
import reference

def draw(scene,out):
    py=out.parent/'reference.py'
    py.write_text(reference.adapter())
    subprocess.run([os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),
                    '-b','-t','8','--factory-startup','--python-exit-code','1','-P',py,
                    '--',scene.resolve(),out.resolve(),'--indices','0','1','--samples','4','--cpu'],check=True)

def movie(exe,scene,dest,tmp,flags=sweep.COMMON,crf=17):
    # Read each completed PNG once. The next file or a clean process exit marks completion.
    count=48
    out=tmp/'clip'
    cmd=[exe,'--legacy-packet','--scene',scene/'scene.json','--out',out,'--count',str(count),'--capture',*flags]
    hashes=[]
    with subprocess.Popen(cmd) as player:
        try:
            with subprocess.Popen(['ffmpeg','-v','error','-f','rawvideo','-pix_fmt','rgb24','-s','3840x2160',
                                   '-r','24','-i','-','-c:v','libx264','-crf',str(crf),'-preset','fast',
                                   '-pix_fmt','yuv420p','-movflags','+faststart',dest],stdin=subprocess.PIPE) as enc:
                for i in range(count):
                    while player.poll() is None and not (out/f'{i+1:06d}.png').exists():
                        time.sleep(.03)
                    path=out/f'{i:06d}.png'
                    x=sweep.rgb(path)
                    hashes.append(hashlib.sha256(x).hexdigest())
                    enc.stdin.write(x.tobytes())
                    path.unlink()
            if enc.returncode or player.wait():
                raise RuntimeError('movie export failed')
        finally:
            if player.poll() is None:
                player.terminate()
    frames=subprocess.check_output(['ffprobe','-v','error','-count_frames','-select_streams','v:0',
                                    '-show_entries','stream=width,height,nb_read_frames','-of','json',dest])
    s=json.loads(frames)['streams'][0]
    if (s['width'],s['height'],int(s['nb_read_frames']))!=(3840,2160,count):
        raise ValueError('movie decode')
    return dict(crf=crf,decoded=s,distinct=len(set(hashes)),first_pair=hashes[:2],frame_sha256=hashes,
                sequence=hashlib.sha256(''.join(hashes).encode()).hexdigest())

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('cache',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--engine',type=Path,default=sweep.HERE.parent/'engine/world')
    ap.add_argument('--draws',type=Path,help='reuse authenticated temporary CPU draws')
    ap.add_argument('--movie-only',action='store_true')
    a=ap.parse_args()
    exe=a.engine.resolve()
    identity=sweep.engine_id(exe)
    a.out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)
        scene=root/'base'
        garden.build(scene,'base',a.cache,48 if a.movie_only else 16)
        if a.movie_only:
            result=movie(exe,scene,a.out/'walk.mp4',root)
            result.update(engine=identity,inputs=sweep.inputs(scene))
            name='motion'
        else:
            if not a.draws:
                draw(scene,root/'draws')
            sha=hashlib.sha256(reference.adapter().encode()).hexdigest()
            refs,events=reference.codes(a.draws or root/'draws',0,reference.inputs(scene),sha,4)
            result=dict(engine=identity,events=events,seed_difference=sweep.diff(refs[1],refs[2]),rows={})
            name='quality'
            for mode in sweep.MODES:
                out=root/mode
                sweep.run(exe,scene,out,mode,2,True)
                x=np.stack([sweep.rgb(out/f'{i:06d}.png') for i in range(2)])
                result['rows'][mode]=dict(mean=sweep.diff(x,refs[0]),seeds=[sweep.diff(x,y) for y in refs[1:]],
                                          rgb_sha256=[hashlib.sha256(y).hexdigest() for y in x])
                if mode=='faces':
                    Image.fromarray(x[0]).save(a.out/'walk.png')
                    e=x.astype('int16')-refs[0]
                    # Four native centre crops, same location and scale.
                    panels=[x[0],refs[0,0],np.clip(128+4*e[0],0,255),np.clip(128+4*(e[1]-e[0]),0,255)]
                    crops=[p[825:1465,1770:2730].astype('uint8') for p in panels]
                    Image.fromarray(np.vstack([np.hstack(crops[:2]),np.hstack(crops[2:])])).save(a.out/'errors.png')
        if sweep.engine_id(exe)!=identity:
            raise ValueError('engine changed')
        with (a.out/(name+'.json')).open('x') as f:
            json.dump(result,f,indent=1,allow_nan=False)
            f.write('\n')

if __name__=='__main__':
    main()
