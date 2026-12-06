"""Calibrated native crops or explicit preliminary dense screens. Retain compact scores only."""
import hashlib,shutil
from PIL import Image,ImageDraw
import numpy as np
import finite,positive_reference
from jointopt import run,need,exe,l,M

def rms(a):return round(float(np.mean(np.square(a,dtype='f8'))**.5),6)
def fields(e):
    f=e.astype('f4')
    return np.concatenate((f,np.diff(f,axis=0)))
def compare(d,a,xy,keys,scene):
    x,y=xy
    def read(k,path):
        z=run.invoke(path,d/'sphere',k,2,0,d/'rgb',[0,1],frames=d/'track.json')
        shutil.rmtree(d/'rgb');return np.stack([z[i] for i in (0,1)]).astype('u1')
    if a.screen:
        run.MODES['S256']=l.flags('S256')
        z=read('S256',d/'engine/world')
        truth=np.repeat(z[:,None,y:y+240,x:x+240],3,axis=1).astype('f4')
    else:
        positive_reference.prepare()
        src=finite.common.ref.adapter()
        need('if not a.cpu:' in src,'CPU selector')
        finite.common.ref.adapter=lambda:src.replace('if not a.cpu:',"c.device='CPU'\nif False:")
        finite.ids=(0,1)
        truth=np.stack(list(finite.cycles(d,xy).values())).astype('f4')
    rows={};crops={};vectors={};base={}
    def score(row,z,k):
        row[k]=rms(z[:2]);row[k+'Motion']=rms(z[2:])
    split=fields((truth[:,1]-truth[:,2])/2)
    rows['split']=dict(scene=scene);score(rows['split'],split,'rgb')
    for k in keys:
        z=read(k,exe(d,k))
        row=rows[k]=dict(scene=scene,sha=hashlib.sha256(z).hexdigest()[:20])
        name=k[1:]
        if name not in base:base[name]=(k,z)
        key,old=base[name];row['paired']=key
        b=z.astype('i2')-old
        row['peak']=max(abs(b).max(),abs(b[1]-b[0]).max())
        row['changed']=int((b!=0).any(3).sum())
        crop=crops[k]=z[:,y:y+240,x:x+240].copy()
        for j,label in enumerate(('rgb','left','right')):
            e=fields(crop-truth[:,j]);score(row,e,label)
            if not j:
                blocks=np.square(e).reshape(3,15,16,15,16,3).mean((2,4,5))**.5
                vectors[k]=(np.abs(e),blocks)
                row['blockPeak']=round(float(blocks.max()),4)
                f,i,b,c=np.unravel_index(abs(e).argmax(),e.shape)
                row['worst']=' '.join(map(str,(f,x+b,y+i,c,int(e[f,i,b,c]))))
        print(k,row['rgb'],row['rgbMotion'],row['peak'],flush=True)
        if a.table:M.table(a.table,rows)
    # Sparse directed local-veto relation. Absence never means equivalence.
    for k,(e,b) in vectors.items():
        rows[k]['localPass']=' '.join(j for j,(q,v) in vectors.items() if j!=k and
            (b-v).max()<=1 and (e-q).max()<=4)
    if a.table:M.table(a.table,rows)
    if a.plate:
        pairs=[(k,crops[k]) for k in a.show.split()]+[('Dense' if a.screen else 'Cycles sphere',truth[:,0])]
        frames=[]
        for i in (0,1):
            im=Image.new('RGB',(248*len(pairs),266),'#151923');draw=ImageDraw.Draw(im)
            for j,(label,data) in enumerate(pairs):
                draw.text((248*j+4,4),label)
                im.paste(Image.fromarray(data[i].astype('u1')),(248*j+4,22))
            frames.append(im)
        with a.plate.open('xb') as f:frames[0].save(f,format='PNG',save_all=True,append_images=frames[1:],duration=700,loop=0)
