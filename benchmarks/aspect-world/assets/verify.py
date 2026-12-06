from common import *
from PIL import Image
import sys
def check(path):
    p=Path(path)
    for line in (p/'SHA256SUMS').read_text().splitlines():
        h,f=line.split('  ',1); assert digest((p/f).read_bytes())==h,f
    d=json.loads((p/'scene.json').read_text()); frames=json.loads((p/'frames.json').read_text())
    v=np.fromfile(p/d['vertices'],'<f4').reshape(-1,8); i=np.fromfile(p/d['indices'],'<u4').reshape(-1,3)
    assert np.isfinite(v).all() and np.allclose(np.linalg.norm(v[:,3:6],axis=1),1,atol=1e-5) and i.max()<len(v)
    count=0; textures=set(); groups=set(); textured=0
    for b in d['draws']:
        assert b['first']==count and b['count']>0 and b['count']%3==0 and 0<=b['material']<len(d['materials'])
        count+=b['count']; groups.add(b['object'])
        if d['materials'][b['material']]['texture']: textured+=b['count']//3
    assert count==i.size
    for m in d['materials']:
        assert len(m['base'])==4 and len(m['emissive'])==3 and all(0<=x<=1 for x in m['base']+[m['metallic'],m['roughness']])
        for k in ['texture','mrTexture','emissiveTexture']:
            if m[k]:
                with Image.open(p/m[k]) as pic: pic.load()
                textures.add(m[k])
    assert len(frames)==1024 and min(groups)>=0
    for f in frames:
        assert max(groups)<len(f['offsets']) and f['offsets'][0]==[0,0,0]
        a=np.array([f[k] for k in ['forward','right','up']])
        assert np.allclose(unit(a)@unit(a).T,np.eye(3)) and np.linalg.det(a)<0
        assert np.isclose(np.linalg.norm(a[0]),1) and np.isclose(np.linalg.norm(a[1])/np.linalg.norm(a[2]),16/9)
        assert np.isfinite(np.array(f['offsets']+[f[k] for k in f if k!='offsets'])).all()
    for k in ['eye','forward','light','light2','power','power2','tint']:
        assert len(set(tuple(f[k]) for f in frames))==len(frames),k
    for g in groups-{0}: assert len(set(tuple(f['offsets'][g]) for f in frames))==len(frames)
    deg=0
    for start in range(0,len(i),50000):
        tri=v[i[start:start+50000],:3].astype(float)
        deg+=int(np.sum(np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1)==0))
    print(p.name,'verified',len(v),'vertices',len(i),'triangles',deg,'zero-area',len(textures),'maps',textured,'base textured triangles',len(frames),'distinct poses per changing field')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable assertions')
    for path in sys.argv[1:] or ['first','second','town_view']: check(path)
