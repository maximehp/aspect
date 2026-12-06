"""Native paid shader readback. Registered direct physical crop and paired output."""
from PIL import Image,ImageDraw
from progress import f,run,np,log,need
def measure(d,a,poses,xy,unused):
    need(a.scene in ('town','second') and a.radius==1 and not a.secondary,
         'registered reference covers direct nominal Town and Kitchen only')
    finite=f.finite
    ref=finite.common.ref
    old=ref.adapter;src=old()
    need('if not a.cpu:' in src,'CPU selector')
    ref.adapter=lambda:src.replace('if not a.cpu:',"c.device='CPU'\nif False:")
    try:
        finite.ids=(0,1)
        target=np.stack(list(finite.cycles(d,xy).values())).astype('f4')
    finally:ref.adapter=old
    def summary(x):
        return [*np.round(run.pair_rms(x),6),round(float(abs(x).max()),6),
                round(float(abs(x[1]-x[0]).max()),6)]
    fields='crop motion peak peakMotion'.split()
    rows={'split':dict(zip(fields,summary(.5*(target[:,1]-target[:,2]))))}
    x,y=xy;tiles={};keys=a.images.split()
    for k in keys:
        q=run.invoke(d/(('control-' if k[0].isupper() else '')+k)/'world',d/'sphere',k,2,0,d/('frame'+k),[0,1],frames=d/'track.json')
        z=np.stack([q[j] for j in range(2)]).astype('f4')
        if k==keys[0]:base=z
        window=z[:,y:y+240,x:x+240]
        tiles[k]=window.astype('u1')
        e=window-target[:,0];delta=z-base
        i,v,u,_=np.unravel_index(abs(e).argmax(),e.shape)
        r=dict(zip(fields,summary(e)))
        r['cropChanged']=int(np.any(delta[:,y:y+240,x:x+240]!=0,axis=3).sum())
        r.update(dict(zip(('against','delta','deltaMotion','deltaPeak','deltaPeakMotion'),[keys[0],*summary(delta)])))
        r.update(site=f'{i} {x+u} {y+v}',rgb=' '.join(map(str,np.r_[window[i,v,u],target[i,:,v,u].ravel()].astype(int))))
        rows[k]=r;log('image',k,r)
    if a.plate:
        names=[keys[0],*([keys[1]] if len(keys)>2 else []),keys[-1],'Cycles 512']
        tiles[names[-1]]=target[:,0].astype('u1')
        frames=[]
        font=f.sf.font(16)
        for i in range(2):
            im=Image.new('RGB',(256*len(names),324),'#121926');pen=ImageDraw.Draw(im)
            pen.text((8,8),f'{a.scene}    ·    native 3840 × 2160 crop at ({x}, {y})    ·    state {i}',font=font)
            for j,name in enumerate(names):
                pen.text((8+j*256,32),name,font=font);im.paste(Image.fromarray(tiles[name][i]),(8+j*256,56))
            pen.text((8,300),'Native pixel scale    ·    two states, slowed to 0.8 seconds each',font=font)
            frames.append(im)
        with a.plate.open('xb') as stream:
            frames[0].save(stream,format='PNG',save_all=True,append_images=frames[1:],duration=800,loop=0)
    return rows
