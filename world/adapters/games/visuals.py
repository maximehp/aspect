"""Small, labelled inspection copies from the same native gameplay stores."""
import math, subprocess
from PIL import Image, ImageChops, ImageDraw, ImageFont, ImageStat
import play

labels=['Godot Forward+','Aspect   /   compatibility','Aspect   /   experimental return','Aspect   /   experimental direct shadows']
def rgb(p):
    with Image.open(p) as im:return im.convert('RGB')
def rms(a,b):
    return math.sqrt(sum(x*x for x in ImageStat.Stat(ImageChops.difference(a,b)).rms)/3)
def compare(dirs):
    # Native whole image including HUD. Check actual compositor texture age.
    for f in play.SAMPLES:
        ims=[rgb(d/f'{f:04}.png') for d in dirs]
        assert all(im.size==(3840,2160) for im in ims)
        raw=[rgb(d/f'{f:04}-aspect.png') for d in dirs[1:]]
        print('frame',f,'vs authored RMS',[round(rms(ims[0],i),3) for i in ims[1:]],
              'vs texture including HUD',[round(rms(a,b),3) for a,b in zip(ims[1:],raw)])
    # Blue authored surfaces give independent, high-contrast motion markers.
    def mask(p):
        r,g,b=rgb(p).split()
        return ImageChops.subtract(b,ImageChops.lighter(r,g)).point(lambda x:255 if x>80 else 0)
    for f in (245,260,275):
        a=mask(dirs[0]/f'{f:04}.jpg')
        for d in dirs[1:]:
            print('blue mask',f,d.name,a.getbbox(),mask(d/f'{f:04}.jpg').getbbox(),
                  'RMS at offsets -2..2',[round(rms(a,mask(d/f'{j:04}.jpg')),3) for j in range(f-2,f+3)])

def panel(dirs,f,w,suffix):
    h=w*9//16
    font=ImageFont.truetype('/System/Library/Fonts/Supplemental/Arial.ttf',w//37)
    cols=2 if len(dirs)==4 else 3
    image=Image.new('RGB',(w*cols,(h+64)*(len(dirs)//cols)),(19,22,29))
    draw=ImageDraw.Draw(image)
    for i,(d,label) in enumerate(zip(dirs,labels)):
        im=rgb(d/f'{f:04}.{suffix}').resize((w,h),Image.Resampling.LANCZOS)
        x,y=w*(i%cols),(h+64)*(i//cols)
        image.paste(im,(x,y+64))
        draw.text((x+20,y+17),label,font=font)
    draw.text((w*cols-100,17),f'{f:03}',fill='#bbbfc8',font=font)
    return image

def export(dirs,out):
    compare(dirs)
    out.mkdir(parents=True,exist_ok=True)
    panel(dirs,245,960,'png').save(out/'house.png')
    for d,name in zip(dirs,['godot','compatibility','enhanced','shadows']):
        rgb(d/'0245.png').save(out/f'house-{name}.png')
    cmd=['ffmpeg','-loglevel','error','-y','-f','rawvideo','-pixel_format','rgb24','-video_size','1920x1208' if len(dirs)==4 else '2880x604',
         '-framerate','30','-i','-','-c:v','libx264','-crf','16','-pix_fmt','yuv420p','-movflags','+faststart',str(out/'house.mp4')]
    with subprocess.Popen(cmd,stdin=subprocess.PIPE) as proc:
        for i in range(296):proc.stdin.write(panel(dirs,i,960,'jpg').tobytes())
        proc.stdin.close()
    if proc.returncode:raise RuntimeError('movie encode failed')
