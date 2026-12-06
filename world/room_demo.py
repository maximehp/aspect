"""Record one native launcher sequence and report codec loss against source RGB."""
import argparse,csv,json,subprocess,tempfile,shutil
from pathlib import Path
import os
import numpy as np
from PIL import Image
root=Path(__file__).resolve().parent
engine=Path(os.environ.get('ASPECT_ENGINE',root/'engine/world')).resolve()
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('output',type=Path,help='new directory')
out=p.parse_args().output
out.mkdir()
flags=Path(os.environ.get('ASPECT_PRESET',root/'default.args')).read_text().split()
scene=root.parent/'benchmarks/aspect-world/assets/first/scene.json'
count=30
with tempfile.TemporaryDirectory() as t:
    raw=Path(t)/'run'
    subprocess.run([engine,'--scene',scene,'--out',raw,'--count',str(count),'--capture',*flags],check=True)
    rows=list(csv.DictReader((raw/'frames.csv').open()))
    assert len(rows)==count
    shutil.copyfile(raw/'000000.png',out/'room.png')
    movie=out/'room.mp4'
    subprocess.run(['ffmpeg','-loglevel','error','-n','-framerate','30','-i',raw/'%06d.png',
        '-vf','scale=out_color_matrix=bt709,format=yuv420p','-colorspace','bt709','-color_primaries','bt709',
        '-color_trc','iec61966-2-1','-c:v','libx264','-crf','14','-preset','fast','-movflags','+faststart',
        '-metadata','title=Grey & White Room by Wig42, adapted in Aspect World',
        '-metadata','comment=CC BY 3.0 https://creativecommons.org/licenses/by/3.0/ See original and modifications in world/README.md',
        movie],check=True)
    ss=peak=0
    with subprocess.Popen(['ffmpeg','-loglevel','error','-i',movie,'-f','rawvideo','-pix_fmt','rgb24','-'],stdout=subprocess.PIPE) as proc:
        for j in range(count):
            with Image.open(raw/f'{j:06}.png') as im:
                assert im.size==(3840,2160)
                a=np.asarray(im.convert('RGB'))
            b=np.frombuffer(proc.stdout.read(a.nbytes),np.uint8).reshape(a.shape)
            d=np.abs(a.astype(np.int16)-b)
            peak=max(peak,int(d.max()))
            ss+=int(np.square(d,dtype=np.int32).sum())
        assert not proc.stdout.read(1) and proc.wait()==0
    ms=np.array([(float(r['done_us'])-float(r['begin_us']))/1000 for r in rows])
    result=dict(options=flags,frames=count,playback_fps=30,codec_rgb_rms=(ss/(count*a.size))**.5,
                codec_peak=peak,capture_wall_ms=[float(ms.min()),float(np.median(ms)),float(ms.max())],
                missed=int((ms>25/6).sum()),peak_sampled_metal=max(int(r['allocated_bytes']) for r in rows))
    (out/'room.json').write_text(json.dumps(result,indent=2)+'\n')
