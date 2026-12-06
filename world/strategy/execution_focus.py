"""Postselected cheaper-control check at the largest Kitchen display change."""
import argparse,shutil,sys
from pathlib import Path
sys.dont_write_bytecode=True
import execution as x,survivor_images as si
from execution import M,s,scratch,p,need
from payable import np,run
from PIL import Image,ImageDraw
def main(d):
    t=argparse.ArgumentParser(description=__doc__)
    t.add_argument('--plate',type=Path,required=True)
    t.add_argument('--table',type=Path,required=True)
    a=t.parse_args()
    need(not a.plate.exists() and not a.table.exists(),'fresh outputs required')
    a.scene='second';a.packet=None;a.radius=1
    x.install()
    p.install()
    names={'9256':'Grouped 64 of 256','X256':'Compiled 256','v256':'Adaptive 256'}
    p.prepare(d,a,list(names))
    u,v=2436,390
    full=si.reference(d,a,(u-120,v-120),True)
    ref=full[:,0]
    # The two strongest changes with width are nearby. A single
    # additional crop checks both using the actual exported coordinates.
    width=si.reference(d,a,(640,31),True)
    sites={}
    for px,py in [(760,151),(777,168)]:
        sites[f'{px}-{py}']={tag:' '.join(map(str,width[:,i,py-31,px-640].astype(int).ravel()))
                              for i,tag in enumerate(('mean','half0','half1'))}
    M.table(a.table.with_suffix('.width.csv'),sites)
    crops={}
    for k in names:
        q=run.invoke(p.exe(d,k),d/'sphere',k,2,0,d/'image',[0,1],frames=d/'track.json')
        crops[k]=np.stack([q[j][v-120:v+120,u-120:u+120] for j in range(2)]).astype('f4')
        shutil.rmtree(d/'image')
    rows={}
    def stats(k,img,e):
        s0,s1=run.pair_rms(e)
        rows[k]=dict(centres=' '.join(map(str,img[:,120,120].astype(int).ravel())),
                     spatial=round(s0,6),motion=round(s1,6),peak=abs(e).max())
    for k,img in crops.items():stats(k,img,img-ref)
    stats('reference',ref,(full[:,1]-full[:,2])/2)
    for i in (1,2):stats('half'+str(i),full[:,i],full[:,i]-ref)
    M.table(a.table,rows)
    crops['ref']=ref
    names['ref']='Cycles sphere 256 + 256'
    frames=[]
    for i in range(2):
        im=Image.new('RGB',(1000,332),'#101921')
        draw=ImageDraw.Draw(im)
        def text(x,y,t):draw.text((x,y),t,font=s.p.f.sf.font(15))
        text(8,6,f'Kitchen    /    native 3840 × 2160    /    state {i}    /    centre (2436, 390)')
        for j,(k,img) in enumerate(crops.items()):
            left=8+j*248
            text(left,31,names[k])
            im.paste(Image.fromarray(img[i].astype('u1')),(left,55))
            # Alignment marks stay outside the native data.
            draw.line((left+120,49,left+120,53),fill='white')
            draw.line((left-5,175,left-1,175),fill='white')
        text(8,303,'One output pixel per image pixel    /    ordinary exposure    /    0.9 seconds per state for inspection')
        frames.append(im)
    frames[0].save(a.plate,save_all=True,append_images=frames[1:],duration=900,loop=0)
if __name__=='__main__':raise SystemExit(scratch.managed(main))
