"""Show a gain and a loss at native scale. Inputs are ordinary pose-zero PNGs."""
from pathlib import Path
import argparse
import numpy as np
from PIL import Image, ImageDraw, ImageFont

def plate(previous,current,cache,path,control):
    def read(p):
        with Image.open(p) as im:
            if im.size!=(3840,2160): raise ValueError('native only')
            return np.asarray(im.convert('RGB'))
    a,b,c=map(read,(previous,current,control))
    r=np.load(cache,mmap_mode='r')[0,0].astype('f')
    def tiles(x):
        return ((x-r)**2).reshape(8,270,8,480,3).mean((1,3,4))
    gain=tiles(a)-tiles(b)
    img=Image.new('RGB',(1976,754),'#131919')
    d=ImageDraw.Draw(img)
    font=ImageFont.truetype('/System/Library/Fonts/Helvetica.ttc',21)
    def text(x,y,t): d.text((x,y),t,fill='#f6f4ed',font=font)
    for i,name in enumerate(('Previous Aspect   /   query maps','Current Aspect   /   automatic','Diagnostic   /   alpha-aware shadow rays','Cycles   /   2 × 4 samples')):
        text(16+488*i,14,name)
    for j,k in enumerate((gain.argmax(),gain.argmin())):
        y,x=divmod(int(k),8)
        v=48+j*330
        title=('Largest improvement','Largest regression' if gain.min()<0 else 'Smallest improvement')[j]
        text(16,v,f'{title} in mean squared error     ({x*480}, {y*270})     Previous to current RGB RMS     '
                  f'{tiles(a)[y,x]**.5:.2f}   to   {tiles(b)[y,x]**.5:.2f}')
        for i,f in enumerate((a,b,c,r)):
            patch=f[y*270:y*270+270,x*480:x*480+480].astype('uint8')
            img.paste(Image.fromarray(patch),(16+488*i,v+32))
    text(16,712,'Trail   /   pose 0     •     Native 480 × 270 crops from 3840 × 2160     •     Same exposure     •     Previous and diagnostic use implicit gradients     •     Reference noise remains')
    img.save(path)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('previous','current','common0','out'):
        p.add_argument(k,type=Path)
    p.add_argument('control',type=Path)
    a=p.parse_args()
    plate(a.previous,a.current,a.common0,a.out,a.control)
