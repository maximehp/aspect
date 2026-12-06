"""Score separate native captures. Encode the two live host windows for inspection."""
from pathlib import Path
import subprocess, numpy as np
from PIL import Image,ImageDraw,ImageFont
from bench import FRAMES,require

def rgb(x):
    x=np.clip(x,0,1)
    return np.rint(255*np.where(x>.0031308,1.055*x**(1/2.4)-.055,12.92*x)).astype('f4')

def rms(x):
    return float(np.sqrt(np.mean(x*x,dtype='f8')))

def score(paths,ref):
    for i in FRAMES[::2]:
        draws=np.stack([[np.load(ref/f'{f}-{seed}.npy') for f in (i,i+1)] for seed in (2031,2032)])
        pooled=rgb(draws.mean(axis=0))
        halves=rgb(draws)
        del draws
        for j,root in enumerate(paths):
            a=np.stack([np.array(Image.open(root/f'{f:04}.png').convert('RGB'),dtype='f4') for f in (i,i+1)])
            require(a.shape==pooled.shape==(2,2160,3840,3),'non-native pair')
            # State hashes can agree while forced drawing uses stale scene transforms.
            # Check both directions of motion against independent physical frames.
            own=[rms(a[f]-pooled[f]) for f in range(2)]
            swapped=[rms(a[f]-pooled[1-f]) for f in range(2)]
            print(i,root.name,'same and adjacent physical RMS',own,swapped)
            require(all(x<y for x,y in zip(own,swapped)),'image registration failed')
            for label,res in [('noise',(halves[0]-halves[1])/2),('pooled',a-pooled),
                              ('seed1',a-halves[0]),('seed2',a-halves[1])]:
                if j and label=='noise':continue
                for metric,x in [('space',res),('change',np.diff(res,axis=0))]:
                    tiles=np.sqrt(np.mean((x*x).reshape(len(x),18,120,32,120,3),axis=(0,2,4,5)))
                    y,u=np.unravel_index(np.argmax(tiles),tiles.shape)
                    print(i,root.name,label,metric,round(rms(x),3),'centre 480 square',round(rms(x[:,840:1320,1680:2160]),3),
                          'worst 120 tile',round(float(tiles[y,u]),3),'at',u*120,y*120)

def font(size):
    for name in ['/System/Library/Fonts/Supplemental/Arial.ttf','DejaVuSans.ttf']:
        try:return ImageFont.truetype(name,size)
        except OSError:pass
    return ImageFont.load_default(size=size)

def panel(images,titles,subtitle):
    width,height=images[0].size
    canvas=Image.new('RGB',(2*width,height+92),'#151b24')
    draw=ImageDraw.Draw(canvas)
    for j,img in enumerate(images):
        canvas.paste(img,(j*width,52))
        draw.text((18+j*width,11),titles[j],font=font(25),fill='white')
    draw.text((18,height+62),subtitle,font=font(18),fill='#cfdae8')
    return canvas

def media(paths,out,movie):
    out.mkdir(parents=True,exist_ok=True)
    titles=['Godot 4.7.2   /   Forward+','Aspect World   /   Metal']
    credit='First Gems    ·    Marble Game by Terry Hearst    ·    Same physics, controls and camera'
    still=panel([Image.open(p/'0274.png').convert('RGB').resize((1600,900),Image.Resampling.LANCZOS) for p in paths],
                titles,credit+'    ·    Native 3840 × 2160 views scaled for comparison')
    still.save(out/'marble.png')
    Image.open(paths[1]/'0274.png').convert('RGB').save(out/'marble-native.png')
    if movie:
        # The HUD belongs to Godot in both halves. Each 60 Hz simulation frame
        # pair contributes every second frame for 30 Hz playback.
        cmd=['ffmpeg','-v','error','-y','-f','rawvideo','-pixel_format','rgb24','-video_size','1920x632',
             '-framerate','30','-i','-','-an','-vcodec','libx264','-crf','17','-pix_fmt','yuv420p','-movflags','+faststart',str(out/'marble.mp4')]
        with subprocess.Popen(cmd,stdin=subprocess.PIPE) as proc:
            for f in range(0,321,2):
                imgs=[Image.open(p/f'{f:04}.jpg').convert('RGB') for p in paths]
                require(all(im.size==(960,540) for im in imgs),'unexpected window')
                proc.stdin.write(panel(imgs,titles,credit+'    ·    Scaled game windows with HUD    ·    Simulation-time playback').tobytes())
            proc.stdin.close()
            require(proc.wait()==0,'movie encoding failed')
