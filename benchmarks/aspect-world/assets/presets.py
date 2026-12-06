from common import *
import zipfile,xml.etree.ElementTree as ET,io,sys
from PIL import Image

def obj(data):
    a={b'v':[],b'vn':[],b'vt':[]}; ids={}; idx=[]
    for line in data.splitlines():
        w=line.split()
        if not w: continue
        if w[0] in a: a[w[0]].append(list(map(float,w[1:])))
        if w[0]==b'f':
            assert len(w)==4
            idx.extend(ids.setdefault(k,len(ids)) for k in w[1:])
    ii=np.array([[int(t or 0)-1 for t in k.split(b'/')] for k in ids])
    assert ii[:,[0,2]].min()>=0
    uv=np.array(a[b'vt'])[ii[:,1],:2] if a[b'vt'] else np.zeros((len(ii),2))
    uv[:,1]=1-uv[:,1]
    return np.array(a[b'v'])[ii[:,0]],np.array(a[b'vn'])[ii[:,2]],uv,idx

def build(n,out,sha,source):
    raw=(source/(n+'.zip')).read_bytes()
    if digest(raw)!=sha: raise ValueError('source digest')
    z=zipfile.ZipFile(io.BytesIO(raw)); read=lambda f:z.read(n+'/'+f)
    r=ET.fromstring(read('scene_v3.xml')); w=World(out)
    (w.path/'LICENSE.txt').write_bytes(read('LICENSE.txt'))
    mat={}
    for x in r.findall('.//bsdf[@id]'):
        name=x.get('id'); mat[name]=len(w.materials)
        metal=any('conductor' in b.get('type','') for b in x.iter('bsdf')) or 'Mirror' in name
        rgb=[.65]*3; tex=None; cut=-1
        for a in x.iter():
            if a.get('name') not in ['reflectance','diffuse_reflectance','specular_reflectance']: continue
            if a.tag=='rgb': rgb=list(map(float,a.get('value').replace(',',' ').split())); break
            if a.tag=='texture':
                f=a.find('string').get('value'); tex=Path(f).name; rgb=[1]*3
                (w.path/tex).write_bytes(read(f))
                if name=='LeavesBSDF':
                    im=Image.open(io.BytesIO(read(f))).convert('RGBA')
                    im.putalpha(Image.open(io.BytesIO(read('textures/leaf_mask.png'))).convert('L'))
                    im.save(w.path/tex); cut=.5
                break
        a=x.find(".//float[@name='alpha']")
        rough=math.sqrt(float(a.get('value'))) if a is not None else (.12 if metal else .67)
        w.materials.append(dict(name=name,base=rgb+[1],texture=tex,metallic=int(metal),roughness=rough,cutoff=cut,mrTexture=None,emissive=[0,0,0],emissiveTexture=None))
    groups=[['Sofa','SofaLegs'],['Painting','PaintingBack'],['Branches','Leaves','PlantPot','Dirt']] if n=='living-room' else [['Radio','BushLogo'],['Book','LeftPage'],['Carrots'],['Kettle'],['Cutlery']]
    matrix=lambda x:np.fromstring(x.find('transform/matrix').get('value'),sep=' ').reshape(4,4)
    for x in r.findall("shape[@type='obj']"):
        name=x.find('ref').get('id'); g=next((j+1 for j,keys in enumerate(groups) if name.startswith(tuple(keys))),0)
        f=x.find('string').get('value')
        w.add(*obj(read(f)),matrix(x),mat[name],g,name=x.get('id'),source=f)
    cam=r.find('sensor'); T=matrix(cam); h=math.tan(math.radians(float(cam.find('float').get('value')))/2)
    w.finish(motion(T[:3,3],T[:3,2],h,1,len(groups)),source=n,sha256=sha,groups=groups)
