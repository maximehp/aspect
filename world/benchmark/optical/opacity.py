"""Bilinear UV-box certificates per fixed level. No trilinear or motion claim."""
import json,sys
from pathlib import Path
import numpy as np
from PIL import Image
r=Path(sys.argv[1])
s=json.loads((r/'scene.json').read_text())
d=s['draws'][int(sys.argv[2])]
m=s['materials'][d['material']]
v=np.memmap(r/s.get('vertices','vertices.bin'),dtype='<f4',mode='r').reshape(-1,8)
ix=np.memmap(r/s.get('indices','indices.bin'),dtype='<u4',mode='r')
uv=v[ix[d['first']:d['first']+d['count']],6:].reshape(-1,3,2)
a=np.asarray(Image.open(r/m['texture']).convert('RGBA'))[:,:,3].astype(float)*m['base'][3]/255
bounds=np.c_[uv.min(1),uv.max(1)]
points,inv=np.unique(uv.reshape(-1,2),axis=0,return_inverse=True)
clear=np.ones(len(uv),bool)
opaque=clear.copy()
for level in range(20):
    h,w=a.shape
    # A wrapped or very wide box is unresolved in this simple certificate.
    lo=np.floor(bounds[:,:2]*[w,h]-.5).astype(int)
    hi=np.floor(bounds[:,2:]*[w,h]-.5).astype(int)+2
    size=hi-lo
    ok=(size<=[w*2,h*2]).all(1)
    x,y=(lo%[w,h]).T
    X,Y=np.minimum(lo%[w,h]+size,[3*w,3*h]).T
    sat=np.pad(np.tile(a>=m['cutoff'],(3,3)),1).cumsum(0,dtype=np.int32).cumsum(1,dtype=np.int32)
    hit=sat[Y,X]-sat[y,X]-sat[Y,x]+sat[y,x]
    black=ok&(hit==0);white=ok&(hit==size.prod(1))
    clear&=black;opaque&=white
    x,y=(points*[w,h]-.5).T
    i,j=np.floor(x).astype(int),np.floor(y).astype(int)
    x-=i;y-=j
    r0=(1-x)*a[j%h,i%w]+x*a[j%h,(i+1)%w]
    r1=(1-x)*a[(j+1)%h,i%w]+x*a[(j+1)%h,(i+1)%w]
    value=((1-y)*r0+y*r1)[inv].reshape(-1,3)
    lit=(value>m['cutoff']).any(1)
    dark=(value<m['cutoff']).any(1)
    print('max removable',1-lit.mean(),'mixed lower',(lit&dark).mean())
    print(level,black.mean(),white.mean(),1-black.mean()-white.mean(),'all finer through this level',clear.mean(),opaque.mean())
    if h==w==1:break
    if h%2 or w%2:raise ValueError('square power-of-two texture required')
    a=a.reshape(h//2,2,w//2,2).mean((1,3))
