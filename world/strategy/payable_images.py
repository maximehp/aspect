"""Two-state explicit sphere comparison. Read only requested native images."""
import sys
sys.dont_write_bytecode=True
import argparse,shutil
from pathlib import Path
from PIL import Image,ImageDraw
import payable as p,survivor_images as si
from payable import np,s,need,log,run
def main(d):
    parser=argparse.ArgumentParser()
    parser.add_argument('scene')
    parser.add_argument('--packet',type=Path)
    parser.add_argument('--modes',required=True)
    parser.add_argument('--table',type=Path,required=True)
    parser.add_argument('--plate',type=Path)
    parser.add_argument('--focus',type=int,nargs=2,metavar=('X','Y'))
    parser.add_argument('--return-check',action='store_true')
    parser.add_argument('--show',default='O256 =256 0256')
    a=parser.parse_args();a.radius=1
    p.install()
    keys=a.modes.split()
    _,xy=p.prepare(d,a,keys)
    full,crop=si.reference(d,a,xy)
    x,y=xy
    rows={'split':si.metrics((full[:,1]-full[:,2])/2,(crop[:,1]-crop[:,2])/2)}
    # Preserve the moving defect at native coordinates in addition to
    # the prospective crop. The focused site is a postselected diagnostic.
    left,top=(3295,156) if a.scene=='second' else (x+40,y+40)
    if a.focus:
        left,top=(v-80 for v in a.focus)
        need(2<=left<=3598 and 2<=top<=1918,'focus outside CPU crop bounds')
    local=si.reference(d,a,(left,top),True) if a.scene=='second' or a.focus else crop[:,:,40:,40:]
    if a.return_check and a.scene=='second':
        # Check the known return losses under the newly explicit lamp shape.
        finite=s.p.f.finite
        ref=finite.common.ref
        old=ref.adapter
        src=old();need('if not a.cpu:' in src,'reference selector')
        ref.adapter=lambda:src.replace('if not a.cpu:',"c.device='CPU'\nif False:")
        try:
            checks=[]
            for pose,u,v in ((7,811,547),(7,3203,424),(1,3367,1147)):
                finite.ids=(pose,)
                checks.append(finite.cycles(d,(u-120,v-120))[pose][:,120,120])
            rows['split']['returnSites']=' '.join(map(str,np.array(checks).astype(int).ravel()))
        finally:
            finite.ids=(0,1)
            ref.adapter=old
    windows={'Cycles sphere':local[:,0,:160,:160].astype('u1')}
    for k in keys:
        out=d/('image'+s.p.tag(k))
        keep=[0,1]+([7] if a.return_check and a.scene=='second' else [])
        q=run.invoke(p.exe(d,k),d/'sphere',k,max(keep)+1,0,out,keep,frames=d/'track.json')
        z=np.stack([q[j] for j in range(2)]).astype('f4')
        shutil.rmtree(out)
        if k==keys[0]:base=z
        part=z[:,y:y+240,x:x+240]
        w=z[:,top:top+160,left:left+160]
        windows[k]=w.astype('u1')
        r=si.metrics(z-full[:,0],part-crop[:,0])
        for label,img,ref in [('all',z,full),('patch',part,crop),('focus',w,local[:,:,:160,:160])]:
            e=img-ref[:,1];f=img-ref[:,2]
            r[label+'Halves']=' '.join(f'{v:.6f}' for d0 in (e,f) for v in run.pair_rms(d0))
            r[label+'Cross']=round(float(np.mean(e*f,dtype='f8')),6)
            r[label+'MotionCross']=round(float(np.mean((e[1]-e[0])*(f[1]-f[0]),dtype='f8')),6)
            del e,f
        delta=z-base
        for label,err in [('space',np.max(abs(delta),axis=(0,3))),('time',np.max(abs(delta[1]-delta[0]),axis=2))]:
            v,u=np.unravel_index(err.argmax(),err.shape)
            r[label]=' '.join(map(str,np.r_[err[v,u],u,v,base[:,v,u].ravel(),z[:,v,u].ravel(),full[:,:,v,u].ravel()].astype(int)))
        r.update(against=keys[0],changed=int(np.any(delta,axis=3).sum()),witness=' '.join(map(str,np.r_[w[:,80,80].ravel(),local[:,:,80,80].ravel()].astype(int))),
                 build=s.comparison.fingerprint(run.files(p.exe(d,k).parent)))
        if 7 in keep:
            r['returnSites']=' '.join(map(str,np.r_[q[7][547,811],q[7][424,3203],q[1][1147,3367]].astype(int)))
        rows[k]=r
        log(k,*[r[j] for j in ('spatial','motion','crop','changed','space','witness')])
        p.M.table(a.table,rows)
    if a.plate:
        need(not a.plate.exists(),'fresh output')
        names=a.show.split()+['Cycles sphere']
        frames=[]
        for i in range(2):
            im=Image.new('RGB',(176*len(names)+8,246),'#101921')
            pen=ImageDraw.Draw(im)
            def text(x,y,t):pen.text((x,y),t,font=s.p.f.sf.font(15))
            text(8,7,f'{"Kitchen" if a.scene=="second" else a.scene}   ·   native 3840 × 2160 crop ({left}, {top})   ·   state {i}')
            for j,k in enumerate(names):
                text(8+176*j,32,dict(O256='Prior 256',Q256='Full material 256',**{'=256':'Four terms 256','0256':'Six terms 256','_256':'Strict six 256','D256':'Grouped 256','R1024':'Strict pages 1024','S1024':'Hardware 1024'}).get(k,k))
                im.paste(Image.fromarray(windows[k][i]),(8+176*j,56))
            text(8,220,'Native pixel scale   ·   0.8 seconds per state   ·   diagnostic playback')
            frames.append(im)
        frames[0].save(a.plate,save_all=True,append_images=frames[1:],duration=800,loop=0)
if __name__=='__main__':raise SystemExit(p.scratch.managed(main))
