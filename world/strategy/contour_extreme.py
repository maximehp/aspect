"""Recheck the largest 35 or 36 vs 31 change at a given pose with a fresh Cycles crop."""
import sys
sys.dont_write_bytecode=True
import domain_frontier as f
from domain_frontier import np,scratch,log,finite,argparse,need,Image,ImageDraw

def plate(path,names,images,xy,box,title):
    x,y=xy;u,v=box
    im=Image.new('RGB',(1072,642),'#112132')
    pen=ImageDraw.Draw(im)
    def label(x,y,s,size=18,ink='#eff8ff'):
        pen.text((x,y),s,font=f.sf.font(size),fill=ink)
    label(20,13,f'{title}    /    changed contribution at ({x}, {y})',24)
    label(20,50,'Native 4K crop at normal exposure above. The same 40 × 40 pixels appear 6× larger below. No brightness gain.',17)
    for i,(name,a) in enumerate(zip(names,images)):
        h=20+264*i
        label(h,83,name)
        src=Image.fromarray(a.astype('u1'))
        im.paste(src,(h,114))
        px,py=x-u,y-v
        im.paste(src.crop((px-20,py-20,px+20,py+20)).resize((240,240),Image.Resampling.NEAREST),(h,370))
        for a,b in [(h+123,367),(h-3,493)]:
            pen.ellipse((a-2,b-2,a+2,b+2),'#ffc56d')
        label(h,618,'RGB   '+'   '.join(map(str,np.asarray(src)[py,px])),16,'#ffc56d')
    im.save(path)

def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('--scene',choices=['town','second'],required=True)
    p.add_argument('--pose',type=int,required=True)
    p.add_argument('--plate',help='also check 36 and draw the detail plate')
    p.add_argument('--with36',action='store_true')
    p.add_argument('--peak36',action='store_true')
    a=p.parse_args()
    corrected=a.with36 or a.plate or a.peak36
    f.domain_ids.update(X=31,V=35,K=36)
    modes=['X16','V16']+(['K16'] if corrected else [])
    root=d/('corrected' if corrected else 'later');root.mkdir()
    track,_=f.setup(root,a.scene,modes)
    need(a.pose in track,'pose')
    images=[f.sf.image(f.capture(root,k,track,[a.pose])[a.pose]) for k in modes]
    delta=np.abs(images[0]-images[2 if a.peak36 else 1])
    y,x,c=np.unravel_index(delta.argmax(),delta.shape)
    box=(int(np.clip(x-120,2,3840-242)),int(np.clip(y-120,2,2160-242)))
    finite.ids=(a.pose,)
    z,u,v=finite.cycles(root,box)[a.pose]
    ys,xs=np.where(delta.max(2)>32)
    log('pose,peak,box,total over 32',a.pose,x,y,c,box,len(ys))
    for j,i in [(y,x),*list(zip(ys,xs))[:10]]:
        h,w=j-box[1],i-box[0]
        inside=0<=h<240 and 0<=w<240
        log('site',i,j,*[q[j,i] for q in images],
            z[h,w] if inside else '-',.5*(u[h,w].astype(float)-v[h,w]) if inside else '-')
    if a.plate:
        title=('Truck Town' if a.scene=='town' else 'Country Kitchen')+f'    /    pose {a.pose}'
        crops=[q[box[1]:box[1]+240,box[0]:box[0]+240] for q in images]
        for q in crops:log('crop RMS',np.square(q-z).mean()**.5)
        plate(a.plate,['31    Silhouette','35    Opening sampler','36    Revised sampler','Cycles    512 paths'],[*crops,z],(x,y),box,title)
if __name__=='__main__':sys.exit(scratch.managed(main))
