"""Registered native motion and localized physical checks for survivor comparisons."""
import sys
sys.dont_write_bytecode=True
import shutil
from PIL import Image,ImageDraw
import survivor as s
from survivor import np,need,run,log
def metrics(e,c):
    values=[*run.pair_rms(e),run.worst(run.tile(e))[0],run.worst(run.tile(e[1]-e[0]))[0],*run.pair_rms(c),abs(c).max()]
    return dict(zip('spatial motion worst worstMotion crop cropMotion cropPeak'.split(),np.round(values,6)))
def reference(d,args,xy,local=False):
    if args.scene in ('first','sponza'):
        ext=s.p.p.x
        (d/'cycles.py').write_text(ext.adapter(False))
        if local:return ext.cycles(d,256,False,clip=xy,reference=True).astype('f4')
        return ext.cycles(d,16,False,reference=True).astype('f4'),ext.cycles(d,256,False,clip=xy,reference=True).astype('f4')
    finite=s.p.f.finite
    finite.ids=(0,1)
    if not local:full=finite.cycles(d)
    ref=finite.common.ref
    old=ref.adapter
    src=old();need('if not a.cpu:' in src,'reference selector')
    ref.adapter=lambda:src.replace('if not a.cpu:',"c.device='CPU'\nif False:")
    try:crop=finite.cycles(d,xy)
    finally:ref.adapter=old
    q=np.stack(list(crop.values())).astype('f4')
    return q if local else (np.stack(list(full.values())).astype('f4'),q)
def measure(d,keys,args,xy):
    full,crop=reference(d,args,xy)
    x,y=xy
    rows={'split':metrics((full[:,1]-full[:,2])/2,(crop[:,1]-crop[:,2])/2)}
    tiles={};checks={xy:crop};previous={}
    pairs=[]
    for n in ('8','64','256'):
        for l,h in [('S','O'),('G','g'),('G','d'),('S','F'),('O','F'),('a','P'),('I','E'),('J','P'),('H','I'),('O','e'),('S','s'),('P','q'),('a','q')]:
            if l+n in keys and h+n in keys:
                pairs.append(tuple(sorted((l+n,h+n),key=keys.index)))
    for k in keys:
        out=d/('check'+s.p.tag(k))
        keep=[0,1]
        if args.scene=='second' and args.radius==1:keep.append(7)
        if args.scene=='town' and args.radius==1 and k in ('H64','I64','O64','P64','I256','P256'):keep.append(15)
        q=run.invoke(s.exe(d,k),d/'sphere',k,max(keep)+1,0,out,keep,frames=d/'track.json')
        z=np.stack([q[j] for j in range(2)]).astype('f4')
        if k==keys[0]:base=z
        window=z[:,y:y+240,x:x+240]
        tiles[k]=window.astype('u1')
        r=metrics(z-full[:,0],window-crop[:,0])
        # Cross products remove independent half-estimate variance in
        # expectation about the mean *displayed half*, subject to shared
        # systematic error. They do not prove agreement with a noise-free
        # linear reference. Keep negative values and local discrepancies.
        for label,img,ref in [('all',z,full),('patch',window,crop)]:
            e=img-ref[:,1];f=img-ref[:,2]
            r[label+'Halves']=' '.join(f'{v:.6f}' for d0 in (e,f) for v in run.pair_rms(d0))
            r[label+'Cross']=round(float(np.mean(e*f,dtype='f8')),6)
            r[label+'MotionCross']=round(float(np.mean((e[1]-e[0])*(f[1]-f[0]),dtype='f8')),6)
            del e,f
        if 7 in keep:r['kitchenSites']=' '.join(map(str,np.r_[q[1][1147,3367],q[7][547,811]].astype(int)))
        if 7 in keep:r['chainSites']=' '.join(map(str,np.r_[q[1][96,1651],q[1][1139,1841],q[1][324,2454],q[7][424,3203]].astype(int)))
        if 15 in keep:r['townContact']=' '.join(map(str,q[15][1668,2193].astype(int)))
        for l,h in pairs:
            if k!=h:continue
            other=previous[l]
            diff=z-other
            i0,y0,x0,_=np.unravel_index(abs(diff).argmax(),diff.shape)
            r['pair_'+l]=' '.join(map(str,np.r_[np.any(diff,axis=3).sum(),abs(diff).max(),abs(diff[1]-diff[0]).max(),i0,x0,y0,
                                        other[i0,y0,x0],z[i0,y0,x0],full[i0,:,y0,x0].ravel()].astype(int)))
            del diff,other
        pairs=[(l,h) for l,h in pairs if h!=k]
        if any(l==k for l,h in pairs):previous[k]=z.astype('u1')
        previous={l:previous[l] for l,h in pairs if l in previous}
        delta=z-base
        i,v,u,_=np.unravel_index(np.abs(delta).argmax(),delta.shape)
        j,t,b,_=np.unravel_index(np.abs(window-crop[:,0]).argmax(),window.shape)
        r.update(against=keys[0],changed=int(np.any(delta,axis=3).sum()),peak=int(abs(delta).max()),
                 peakMotion=int(abs(delta[1]-delta[0]).max()),site=f'{i} {u} {v}',
                 rgb=' '.join(map(str,np.r_[base[i,v,u],z[i,v,u],full[i,:,v,u].ravel()].astype(int))),
                 cropSite=f'{j} {x+b} {y+t}',cropRGB=' '.join(map(str,np.r_[window[j,t,b],crop[j,:,t,b].ravel()].astype(int))))
        if k in args.spot.split():
            yy,xx,_=np.unravel_index(np.abs(delta[1]-delta[0]).argmax(),delta.shape[1:])
            for label,U,V in [('space',int(u),int(v)),('motion',int(xx),int(yy))]:
                left=min(max(2,U-120),3598);top=min(max(2,V-120),1918)
                if not left<=U<left+240 or not top<=V<top+240:
                    r[label+'Check']='outside guarded crop';continue
                key=left,top
                if key not in checks:checks[key]=reference(d,args,key,True)
                values=[U,V]
                for j in range(2):
                    values.extend(np.r_[base[j,V,U],z[j,V,U],checks[key][j,:,V-top,U-left].ravel()])
                r[label+'Check']=' '.join(map(str,np.array(values,int)))
        rows[k]=r
        log('screen',k,r)
        s.write(args,'images',rows)
        shutil.rmtree(out)
    if args.plate:
        need(not args.plate.exists(),'use new native crop output')
        names=(args.show.split() if args.show else keys[:3])+['Cycles CPU 512']
        tiles[names[-1]]=crop[:,0].astype('u1')
        frames=[]
        b=40 if args.scene in ('town','sponza') else 0
        width=256-2*b
        for i in range(2):
            im=Image.new('RGB',(width*len(names),327-2*b),'#121926')
            pen=ImageDraw.Draw(im)
            def text(x,y,t):pen.text((x,y),t,font=s.p.f.sf.font(16))
            text(8,8,f'{args.scene}   ·   native 4K crop at ({x+b}, {y+b})   ·   state {i}   ·   radius ×{args.radius:g}')
            for j,name in enumerate(names):
                text(8+j*width,34,name)
                im.paste(Image.fromarray(tiles[name][i,b:240-b,b:240-b]),(8+j*width,58))
            text(8,302-2*b,'Native pixel scale   ·   0.8 seconds per state   ·   diagnostic playback')
            frames.append(im)
        frames[0].save(args.plate,save_all=True,append_images=frames[1:],duration=800,loop=0)
    return rows
