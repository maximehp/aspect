"""Matched native output evidence. No captures persist unless selected explicitly."""
import hashlib,shutil
import survivor_images as si
import lowray as l
from lowray import M,run,s,p,np,need,exe
def images(d,a,xy,modes,rows):
    x,y=xy
    if a.screen:
        k='S256'
        run.MODES[k]=l.flags(k)
        q=run.invoke(d/'engine/world',d/'sphere',k,2,0,d/'truth',[0,1],frames=d/'track.json')
        z=np.stack([q[i] for i in (0,1)]).astype('f4')
        full=np.repeat(z[:,None],3,axis=1)
        crop=full[:,:,y:y+240,x:x+240]
    else:full,crop=si.reference(d,a,xy)
    rows['split']=si.metrics((full[:,1]-full[:,2])/2,(crop[:,1]-crop[:,2])/2)
    seen={};panels={};area=a.focus or (x+120,y+120)
    u,v=area;w=112
    if a.plate:
        need(not a.plate.exists(),'new plate path')
        patch=si.reference(d,a,(u-120,v-120),True) if area!=(x+120,y+120) else crop
        panels['CPU sphere']=patch[:,0,120-w:120+w,120-w:120+w].astype('u1')
    samples={'second':[(760,151),(777,168),(2436,390),(3019,777),(1245,354),(3367,1147)],
             'town':[(1207,1444)],'sponza':[(2108,83)]}.get(a.scene,[])
    for k in modes:
        q=run.invoke(exe(d,k),d/'sphere',k,2,0,d/'rgb',[0,1],frames=d/'track.json')
        shutil.rmtree(d/'rgb')
        z=np.stack([q[i] for i in (0,1)])
        if a.plate and k in a.show.split():panels[k]=z[:,v-w:v+w,u-w:u+w].copy()
        r=rows[k];r['sha']=hashlib.sha256(z).hexdigest()
        b=z.astype('f4');e=b-full[:,0]
        roi=b[:,y:y+240,x:x+240]
        r.update(si.metrics(e,roi-crop[:,0]))
        for name,raw,ref in [('full',b,full),('patch',roi,crop)]:
            a0,a1=raw-ref[:,1],raw-ref[:,2]
            r[name+'Cross']=round(float(np.mean(a0*a1,dtype='f8')),6)
            r[name+'MotionCross']=round(float(np.mean((a0[1]-a0[0])*(a1[1]-a1[0]),dtype='f8')),6)
            r[name+'Halves']=' '.join(f'{v:.5f}' for q0 in (a0,a1) for v in run.pair_rms(q0))
        for px,py in samples:r[f'x{px}y{py}']=' '.join(map(str,z[:,py,px].ravel()))
        if k[0] in 'DT':seen[k]=z
        key={'R':'D','P':'T','F':'D','C':'D','V':'D','Z':'D'}.get(k[0],'?')+k[1:]
        if key in seen:
            o=seen[key].astype('f4')
            r['against']=key
            r['delta'],r['dt']=np.round(run.pair_rms(b-o),6)
            # Worst independently measured improvement and regression,
            # selected by the change in squared RGB error per site.
            for label,f,h,ref in [('s',b,o,full[:,0]),('m',np.diff(b,axis=0),np.diff(o,axis=0),np.diff(full[:,0],axis=0))]:
                delta=((f-ref)**2-(h-ref)**2).sum(3)
                for name,ix in [('loss',delta.argmax()),('win',delta.argmin())]:
                    j,py,px=np.unravel_index(ix,delta.shape)
                    r[label+name]=' '.join(map(str,np.r_[j,px,py,o[:,py,px].ravel(),b[:,py,px].ravel(),full[:,:,py,px].ravel()].astype(int)))
        print(k,*[r[t] for t in ('spatial','motion','worst','crop','cropMotion','cropPeak')],flush=True)
        M.table(a.table,rows)
    if a.plate:
        from PIL import Image,ImageDraw
        frames=[]
        keys=a.show.split()+['CPU sphere']
        for i in (0,1):
            im=Image.new('RGB',(8+(2*w+8)*len(keys),2*w+80),'#101921')
            draw=ImageDraw.Draw(im)
            def title(x,y,z):draw.text((x,y),z,font=s.p.f.sf.font(15))
            title(8,5,f'{a.scene}   /   native 3840 × 2160   /   centre ({u}, {v})   /   state {i}')
            for j,k in enumerate(keys):
                x0=8+(2*w+8)*j
                title(x0,29,k)
                im.paste(Image.fromarray(panels[k][i]),(x0,51))
            title(8,2*w+57,'Actual pixels    /    ordinary exposure    /    diagnostic motion at 0.9 seconds per state')
            frames.append(im)
        frames[0].save(a.plate,save_all=True,append_images=frames[1:],duration=900,loop=0)
def measure(d,a,xy,modes,rows):
    if a.images or a.screen:return images(d,a,xy,modes,rows)
    import lowray_count
    return lowray_count.capture(d,a,modes,rows)
