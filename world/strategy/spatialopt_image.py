"""Two native states. Keep only aggregate errors and one optional display crop."""
import shutil
import numpy as np
from PIL import Image,ImageDraw
from spatialopt import run,p,v,need,log,exe
import positive_reference as ref,finite

def summary(a):
    return tuple(round(float(x),6) for x in ((a*a).mean()**.5,np.abs(a).max()))
def compare(d,xy,a):
    need(run.load(d/'sphere/frames.json')[:2]==run.load(d/'track.json')[:2],'reference pose mismatch')
    need(not (d/'raw').exists(),'pass --packet with a separate public raw packet')
    ref.prepare()
    src=finite.common.ref.adapter()
    need('if not a.cpu:' in src,'CPU selector')
    finite.common.ref.adapter=lambda:src.replace('if not a.cpu:',"c.device='CPU'\nif False:")
    finite.ids=(0,1);x,y=xy
    target=np.stack(list(finite.cycles(d,xy).values())).astype(float)
    truth=target[:,0];split=.5*(target[:,1]-target[:,2])
    keys=a.images.split();refs={};crops={};rows={}
    def fields(row,name,t):
        row[name],row[name+'Max']=summary(t)
        row[name+'Motion'],row[name+'MotionMax']=summary(t[1]-t[0])
    rows['split']={};fields(rows['split'],'rgb',split)
    def base(k):
        u=k.removeprefix('Z');n=u[1:];prefix=k[:-len(u)]
        parent='h' if u[0] in 'ijkmoqsEV' else 'x' if u[0] in 'vwIJK' else 'O'
        key=prefix+parent+n
        prior=keys[:keys.index(k)]
        return key if key in prior else ('O'+n if 'O'+n in prior else keys[0])
    for k in keys:
        out=d/('image'+k)
        q=run.invoke(exe(d,k),d/'sphere',k,2,0,out,[0,1],frames=d/'track.json')
        z=np.stack([q[i] for i in (0,1)]).astype('u1')
        shutil.rmtree(out)
        crop=z[:,y:y+240,x:x+240];crops[k]=crop
        if k in map(base,keys) or k==keys[0] or k.removeprefix('Z')[0]=='A':refs[k]=z
        err=crop-truth
        row=dict(paired=base(k));fields(row,'rgb',err)
        previous=refs[base(k)]
        for name,prior in [('delta',previous),('first',refs[keys[0]])]:
            diff=z.astype('f4')-prior
            fields(row,name,diff)
            row[name+'Changed']=int((diff!=0).any(3).sum())
            i,b,c,ch=np.unravel_index(abs(diff).argmax(),diff.shape)
            row[name+'Site']=f'{i} {c} {b} {ch}'
        old=previous[:,y:y+240,x:x+240]-truth
        row['worse']=float((abs(err)-abs(old)).max())
        row['worseMotion']=float((abs(err[1]-err[0])-abs(old[1]-old[0])).max())
        # A detached-to-detached pass does not also qualify the
        # original delivery. Check the total and incremental differences.
        u=k.removeprefix('Z')
        if u[0]=='D':
            for label,prior in [('total','O'+u[1:]),('increment',k[:-len(u)]+'A'+u[1:])]:
                if prior not in refs:continue
                diff=z.astype('f4')-refs[prior]
                fields(row,label,diff)
                prev=refs[prior][:,y:y+240,x:x+240]-truth
                row[label+'Worse']=float((abs(err)-abs(prev)).max())
                row[label+'WorseMotion']=float((abs(err[1]-err[0])-abs(prev[1]-prev[0])).max())
        i,b,c,ch=np.unravel_index(abs(err).argmax(),err.shape)
        row['site']=f'{i} {x+c} {y+b}'
        row['rgbAtPeak']=' '.join(map(str,np.r_[crop[i,b,c],target[i,:,b,c].ravel()].astype(int)))
        rows[k]=row;v.write(a,'images',rows);log(k,'crop',row['rgb'],'motion',row['rgbMotion'],'vs',base(k),row['deltaMax'])
    if a.plate:
        names={'town':'Truck Town','second':'Country Kitchen','sponza':'Sponza','first':'Grey and White'}
        cols=[(k,crops[k]) for k in a.show.split()]+[('Cycles sphere',truth)]
        frames=[]
        for i in range(2):
            im=Image.new('RGB',(256*len(cols),324),'#111924')
            pen=ImageDraw.Draw(im);font=p.f.sf.font(16)
            pen.text((8,8),f'{names[a.scene]}   ·   native 3840 × 2160 at ({x}, {y})   ·   state {i}',font=font)
            for j,(label,z) in enumerate(cols):
                pen.text((8+256*j,32),label,font=font)
                im.paste(Image.fromarray(z[i].astype('u1')),(8+256*j,56))
            pen.text((8,300),'Native crops   ·   two states slowed for inspection   ·   Cycles averages 512 camera paths per pixel',font=font)
            frames.append(im)
        with a.plate.open('xb') as stream:
            frames[0].save(stream,format='PNG',save_all=True,append_images=frames[1:],duration=800,loop=0)
