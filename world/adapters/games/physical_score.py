"""Score two-seed linear Cycles estimates and native game stores. Requires NumPy.
If Pillow lives in a different interpreter, pass --pil-python."""
import argparse,json,subprocess,sys
from pathlib import Path
import numpy as np

W,H=3840,2160
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('reference',type=Path)
p.add_argument('captures',type=Path,nargs='+',help='Godot first, then compatibility and enhanced')
p.add_argument('--pairs',type=int,nargs='+',default=[145,275])
p.add_argument('--pil-python',default=sys.executable)
p.add_argument('--previews',type=Path)
p.add_argument('--plate',type=Path)
p.add_argument('--labels',nargs='+',help='Plate column names in capture order')
p.add_argument('--detail',type=Path)
p.add_argument('--loss-dir',type=Path)
p.add_argument('--poses',type=Path)
a=p.parse_args()
def load(path):
    raw=subprocess.check_output([a.pil_python,'-c',"""from PIL import Image
import sys
im=Image.open(sys.argv[1])
assert im.size==(3840,2160)
sys.stdout.buffer.write(im.convert('RGB').tobytes())""",str(path)])
    return np.frombuffer(raw,np.uint8).reshape(H,W,3).astype('f4')

def save(path,image,preview=False):
    h,w=image.shape[:2]
    subprocess.run([a.pil_python,'-c',"""from PIL import Image
import sys
im=Image.frombytes('RGB',(int(sys.argv[2]),int(sys.argv[3])),sys.stdin.buffer.read())
if int(sys.argv[4]): im.thumbnail((640,360))
im.save(sys.argv[1])""",str(path),str(w),str(h),str(int(preview))],input=np.rint(image.clip(0,255)).astype('u1').tobytes(),check=True)

def fit(x):
    return (x*(x+.0245786)-.000090537)/(x*(.983729*x+.432951)+.238081)

def display(x,m):
    assert m['mode']==3 and m['contrast']==m['saturation']==1
    first=np.array([[.59719,.35458,.04823],[.076,.90834,.01566],[.0284,.13383,.83777]],'f4')
    second=np.array([[1.60475,-.53108,-.07367],[-.10208,1.10813,-.00605],[-.00327,-.07276,1.07602]],'f4')
    v=fit(np.einsum('...c,kc->...k',np.maximum(x,0)*m['exposure']*1.8,first))
    v=np.einsum('...c,kc->...k',v,second)
    if not np.isfinite(v).all():raise ValueError('invalid reference')
    v=(v*m['brightness']/fit(1.8*m['white'])).clip(0,1)
    return np.where(v>.0031308,1.055*v**(1/2.4)-.055,12.92*v)*255

def rms(x):return round(float(np.sqrt(np.mean(x*x,dtype='f8'))),3)
def score(x):
    # Exclude the top 120 rows, which include the game counter.
    y=x[:,120:]
    return rms(y),rms(y[1]-y[0])
def tile(x):
    y=x[:,120:].reshape(2,17,120,32,120,3)
    return np.sqrt((y*y).mean(axis=(0,2,4,5)))
def edges(x):
    y=x[:,120:].mean(-1)
    return np.minimum(30,np.abs(np.diff(y,axis=-1)[:,:-1])+np.abs(np.diff(y,axis=-2)[:,:,:-1]))
def align(x,r):
    q=edges(x);e=edges(r)
    return sorted((rms(q[:,2:-2,2:-2]-np.roll(e,(t,dy,dx),(0,1,2))[:,2:-2,2:-2]),t,dy,dx)
                  for t in [0,1] for dy in range(-1,2) for dx in range(-1,2))[:2]

crops=[]
for i in a.pairs:
    group=[]
    for f in (i,i+1):
        pose=json.loads(((a.poses or a.captures[0])/f'{f:04}.json').read_text())
        vals=[np.load(a.reference/f'{f}-{s}.npy').astype('f4') for s in (2251,2252)]
        group.append([display(t,pose['tonemap']) for t in (*vals,(vals[0]+vals[1])/2)])
    h,j,r=np.stack(group).transpose(1,0,2,3,4)
    del group
    print(i,'half',score((h-j)/2),'mean',r[:,120:].mean())
    if a.previews:save(a.previews/f'{i}.png',r[0],True)
    samples=[]
    for path in a.captures:
        x=np.stack([load(path/f'{f:04}.png') for f in (i,i+1)])
        samples.append(x)
        d=x-r
        t=tile(d)
        y,z=np.unravel_index(t.argmax(),t.shape)
        print(path.name,'space/change',score(d),'bias',round(float(d[:,120:].mean()),2),'split',score(x-h),score(x-j),'edge registration (error,swap,dy,dx)',align(x,r),'worst',round(t.max(),2),z*120,(y+1)*120,flush=True)
    if len(samples)>=3:
        g,b=samples[:2]
        print('baseline vs Godot',score(b-g))
        for k,e in enumerate(samples[2:],2):
            print(a.captures[k].name,'vs Godot',score(e-g),'vs compatibility',score(e-b))
            delta=tile(e-r)-tile(b-r)
            print('worse tiles >1',int((delta>1).sum()),'better >1',int((delta< -1).sum()))
            for op in (np.argmax,np.argmin):
                y,x=np.unravel_index(op(delta),delta.shape)
                print('delta extreme',x*120,(y+1)*120,[round(float(tile(z-r)[y,x]),3) for z in samples])
        if a.detail and i in (145,275):
            checks=[(200,360,a.detail)] if i==145 else [(1660,1170,a.detail)]
            if i==275 and a.loss_dir:checks.append((2700,900,a.loss_dir))
            for x,y,folder in checks:
                pose=json.loads(((a.poses or a.captures[0])/f'{i:04}.json').read_text())
                v=[np.load(folder/f'{i}-{s}.npy').astype('f4') for s in (2251,2252)]
                lo,hi,ref=[display(z,pose['tonemap']) for z in (*v,(v[0]+v[1])/2)]
                pieces=[z[0,y:y+270,x:x+480] for z in samples]+[ref]
                def local(region):
                    u=[z[region] for z in pieces]
                    print('detail',i,x,y,region,'RMS', [rms(z-u[-1]) for z in u[:-1]],
                          'half',rms((lo-hi)[region]/2),'mean', [round(float(z.mean()),3) for z in u],
                          'Godot RMS',[rms(z-u[0]) for z in u[1:]],
                          'split',[[rms(z-b[region]) for z in u[:-1]] for b in (lo,hi)])
                local(np.s_[:,:])
                if folder==a.loss_dir:
                    region=np.s_[60:180,180:300]
                    local(region)
                    for variant in ('direct','art','block','spot-block','spot-square','open-bulb','point-square'):
                        path=folder.with_name(folder.name+'-'+variant)/f'{i}-2251.npy'
                        alt=display(np.load(path).astype('f4'),pose['tonemap'])[region]
                        print(variant,'mean',round(float(alt.mean()),3),'RMS',[rms(z[region]-alt) for z in pieces])
                crops.append(np.hstack(pieces))
if a.plate:
    if len(crops)!=3:raise ValueError("plate requires default pairs, --detail and --loss-dir")
    labels=a.labels or ['Original Godot','Aspect compatibility','Aspect enhanced']
    if len(labels)!=len(a.captures):raise ValueError('one --labels entry required per capture')
    subprocess.run([a.pil_python,'-c',"""from PIL import Image,ImageDraw,ImageFont
import sys
labels=sys.argv[2:]+['Cycles   /   emitting shell']
w=len(labels)*480
size=w*270*3
img=Image.new('RGB',(w,915),(20,25,27))
data=sys.stdin.buffer.read()
for n,y in enumerate((50,325,600)):
    img.paste(Image.frombytes('RGB',(w,270),data[n*size:(n+1)*size]),(0,y))
d=ImageDraw.Draw(img)
font=ImageFont.truetype('/System/Library/Fonts/Helvetica.ttc',22)
for j,name in enumerate(labels):
    d.text((j*480+14,12),name,font=font)
d.text((14,880),'I Am Good   /   Adrian Bednarek      •      Native crops, frames 145 and 275      •      Cycles, 768 samples per pixel with emitting housings. Sampling noise remains.',font=font)
img.save(sys.argv[1])""",str(a.plate),*labels],input=np.rint(np.vstack(crops)).astype('u1').tobytes(),check=True)
