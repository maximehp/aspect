"""Validate the recorded import bytes independently of the asset producer."""
import hashlib,json
from pathlib import Path
import numpy as np
from PIL import Image

def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def need(x,why):
    if not x: raise ValueError(why)
def audit(root):
    files={}
    for line in (root/'SHA256SUMS').read_text().splitlines():
        h,name=line.split('  ',1)
        need(name==Path(name).name and name not in files and sha(root/name)==h,name)
        files[name]=h
    s=json.loads((root/'scene.json').read_text())
    f=json.loads((root/'frames.json').read_text())
    need(all(k in files for k in ['scene.json','frames.json','vertices.bin','indices.bin']),'missing hashes')
    need((s['vertices'],s['indices'])==('vertices.bin','indices.bin'),'buffers')
    v=np.fromfile(root/s['vertices'],'<f4').reshape(-1,8)
    ix=np.fromfile(root/s['indices'],'<u4')
    need(np.isfinite(v).all() and np.allclose(np.linalg.norm(v[:,3:6],axis=1),1,atol=1e-5),'normals')
    need(ix.max()<len(v),'indices')
    cursor=0
    objs=set()
    for d in s['draws']:
        need(d['first']==cursor and d['count']>0 and d['count']%3==0 and 0<=d['material']<len(s['materials']),'draw')
        cursor+=d['count']
        objs.add(d['object'])
    need(cursor==len(ix) and objs==set(range(len(objs))),'coverage')
    textures={}
    for m in s['materials']:
        need(len(m['base'])==4 and np.isfinite([*m['base'],m['metallic'],m['roughness'],m['cutoff'],*m.get('emissive',[0]*3)]).all(),'material')
        for k in ('texture','mrTexture','emissiveTexture'):
            if name:=m.get(k):
                need(name in files,'image hash')
                with Image.open(root/name) as im:
                    im.load()
                    textures[name]=list(im.size)
    need(len(f)==1024,'sequence')
    changes={}
    for group,keys in dict(camera=['eye','forward','right','up'],lighting=['light','light2','power','power2','ambient'],material=['tint'],geometry=['offsets']).items():
        x=np.array([[t[k] for k in keys] for t in f])
        need(x.shape==(len(f),len(keys),*(([len(objs)] if group=='geometry' else [])+[3])) and np.isfinite(x).all(),group)
        changes[group]=int(np.any(np.diff(x.reshape(len(f),-1),axis=0)!=0,axis=1).sum())
        need(changes[group]==len(f)-1,group+' stationary')
    R,U,F=[np.array([t[k] for t in f]) for k in ('right','up','forward')]
    r,u=[np.linalg.norm(x,axis=1)[:,None] for x in (R,U)]
    need(np.allclose(r/u,16/9) and np.allclose(np.linalg.norm(F,axis=1),1) and np.allclose(np.cross(R/r,U/u),-F),'camera')
    return dict(files=files,vertices=len(v),triangles=len(ix)//3,draws=len(s['draws']),objects=len(objs),textures=textures,changes=changes)
if __name__=='__main__':
    print(json.dumps({k:audit(Path('assets')/k) for k in ('first','second','town_view')},indent=2,sort_keys=True))
