"""Build the woodland sculpture walk as a native World packet."""
import argparse, hashlib, json, subprocess, sys
from math import sin, cos, pi
from pathlib import Path

import numpy as np
from PIL import Image

# trees, ferns, points, spacing between mirrors (m), independent moving ornaments
CASES = dict(fixture=(0,0,2,.77,4), base=(3,40,2,.77,4),
             sparse=(1,8,2,.77,4), grove=(10,240,2,.77,4),
             canopy=(10,40,2,.77,4), thicket=(3,240,2,.77,4),
             eight=(3,40,8,.77,4), many=(3,40,24,.77,4),
             wide=(3,40,2,1.32,4), stacked=(3,40,2,.23,4),
             one=(3,40,2,.77,1), swarm=(3,40,2,.77,32),
             stress=(10,240,24,.23,32))

def rot(a):
    return np.array([[cos(a),0,-sin(a)],[0,1,0],[sin(a),0,cos(a)]])

def unit(x):
    return x/np.linalg.norm(x)

def pose(i,n,lights,moving,jump):
    t=((i*137)%480 if jump else i)*2*pi/480
    eye=np.array([1.25*sin(t),1.75+.18*sin(2*t),6+.4*sin(3*t)])
    f=unit(np.array([.14*sin(1.7*t),1.25,-.55])-eye)
    r=unit(np.cross(f,[0,1,0]))*.79
    u=np.cross(r,f)*9/16
    points=[dict(position=[-3+1.6*sin(1.3*t),5.6,3+sin(t)],power=[56,45+6*sin(3*t),30]),
            dict(position=[3,2.8+.8*cos(t),-1+sin(2*t)],power=[12,23,39+5*cos(4*t)])]
    for j in range(2,lights):
        a=j*2.4
        points.append(dict(position=[4*cos(a+.22*sin(t+j)),1.7+sin(t*(1+j/25)+a),3*sin(a)+.4*cos(3*t+j)],
                           power=[.7+.5*cos(a+t),.65+.5*cos(a+2+t),.7+.5*cos(a+4+t)]))
    offsets=[[0,0,0] for _ in range(n)]
    # Hold disabled baseline movers at their initial pose. Additional movers
    # start at zero displacement, keeping the motion sweep identical at t=0.
    for j in range(max(4,moving)):
        h=t*(1+j/17) if j<moving else 0
        offsets[j+1]=[.21*sin(h+j),.31*cos(2*h+j),.12*sin(3*h-j)]
        if j>=4:
            offsets[j+1]=[x-y for x,y in zip(offsets[j+1],[.21*sin(j),.31*cos(j),.12*sin(-j)])]
    return dict(eye=eye.tolist(),forward=f.tolist(),right=r.tolist(),up=u.tolist(),
                light=points[0]['position'],light2=points[1]['position'],power=points[0]['power'],
                power2=points[1]['power'],lights=points,ambient=[.23,.31,.42],
                tint=[.91+.08*sin(2.7*t),.94,.89+.09*sin(3.3*t)],offsets=offsets)

class Packet:
    def __init__(self,path,instances=False):
        self.instances=instances
        self.prototypes={}
        self.path=path
        path.mkdir(parents=True)
        self.v=(path/'vertices.bin').open('wb')
        self.i=(path/'indices.bin').open('wb')
        self.draws=[]
        self.materials=[]

    def mat(self,name,rgb,rough=.65,metal=0,**kw):
        m=dict(name=name,base=[*rgb,1],roughness=rough,metallic=metal,cutoff=-1,
               texture=None,mrTexture=None,normal=None,normalScale=1,transmission=0,ior=1.5,
               emissive=[0,0,0],emissiveTexture=None)
        m.update(kw)
        self.materials.append(m)
        return len(self.materials)-1

    def add(self,v,ix,m,obj=0):
        self.draws.append(dict(first=self.i.tell()//4,count=ix.size,material=m,object=obj,
                               name=self.materials[m]['name']))
        (ix+self.v.tell()//32).astype('<u4').tofile(self.i)
        v.astype('<f4').tofile(self.v)

    def place(self,v,ix,m,obj,A,t):
        # An explicit placement keeps authored topology and draw ordering.
        # Pin each source array until finish so identity cannot be recycled.
        key=(id(v),id(ix))
        if key not in self.prototypes:
            self.add(v,ix,m,obj)
            self.prototypes[key]=(v,ix,self.draws[-1]['first'])
        else:
            self.draws.append(dict(first=self.prototypes[key][2],count=ix.size,
                                   material=m,object=obj,name=self.materials[m]['name']))
        self.draws[-1]['affine']=np.column_stack((A,t)).tolist()

    def box(self,p,size,m,a=0,obj=0):
        if self.instances:
            # Metric UV scales depend on size. Share only matching box sizes.
            key=('box',tuple(size))
            if key in self.prototypes:
                v,ix=self.prototypes[key]
                self.place(v,ix,m,obj,rot(a).T,p)
                return
        v=[]
        for k in range(3):
            for side in [-1,1]:
                n=np.eye(3)[k]*side
                x=np.eye(3)[(k+1)%3]
                y=np.cross(n,x)
                for s,t in [(-1,-1),(1,-1),(1,1),(-1,1)]:
                    pos=(n+s*x+t*y)*size/2
                    v.append([*pos,*n,pos@x,-pos@y] if self.instances else
                             [*(pos@rot(a)+p),*(n@rot(a)),pos@x,-pos@y])
        v,ix=np.array(v),np.arange(0,24,4)[:,None]+[0,1,2,0,2,3]
        if self.instances:
            self.prototypes[key]=(v,ix)
            self.place(v,ix,m,obj,rot(a).T,p)
        else:
            self.add(v,ix,m,obj)

    def installation(self,spacing):
        y,x=np.mgrid[:256,:256]*2*pi/256
        n=np.stack([.13*np.sin(7*x+2*np.sin(y)),.19*np.cos(12*y+np.sin(3*x)),np.ones_like(x)],2)
        Image.fromarray(np.rint(127.5*(1+n/np.linalg.norm(n,axis=2,keepdims=True))).astype('uint8')).save(self.path/'stone.png')
        soil=self.mat('earth',[.12,.14,.065])
        stone=self.mat('ripple stone',[.34,.32,.28],.46,normal='stone.png')
        copper=self.mat('brushed copper',[.93,.48,.27],.29,1)
        silver=self.mat('silver',[.91,.92,.94],.09,1)
        glass=self.mat('solid pale blue glass',[.79,.96,1],.08,transmission=.97,ior=1.52)
        amber=self.mat('amber ceramic',[.86,.19,.04],.24)
        self.box([0,-.13,0],[44,.24,44],soil)
        for j in range(11):
            self.box([0,.005,5-j],[6,.09,.98],stone)
        for j in range(5):
            self.box([(j-2)*spacing,1.25,-.75*j],[1.06,2.4,.09],silver if j%2==0 else copper,(-1)**j*.44)
        self.box([1.43,1,1.2],[1.04,1.9,.22],glass,-.41)
        for j in range(32):
            a=2.4*j
            self.box([2.45*cos(a),1.08+.048*j,1.7*sin(a)+.8],[.21,.34,.21],
                     amber if j%3 else copper,a,j+1)

    def finish(self,count,lights,moving,jump,frames=None):
        self.v.close()
        self.i.close()
        scene=dict(vertices='vertices.bin',indices='indices.bin',materials=self.materials,draws=self.draws)
        if self.instances: scene['instances']=True
        (self.path/'scene.json').write_text(json.dumps(scene,indent=2))
        if frames is None:
            frames=[pose(i,33,lights,moving,jump) for i in range(count)]
        (self.path/'frames.json').write_text(json.dumps(frames))
        print(self.path,len(self.draws),'draws',sum(d['count'] for d in self.draws)//3,'triangles')

def build(path,case,cache,count=480,jump=False,instances=False):
    if case=='forest':
        import trail
        return trail.build(Packet(path,instances),cache,count,jump,sys.modules[__name__])
    trees,ferns,lights,spacing,moving=CASES[case]
    p=Packet(path,instances)
    p.installation(spacing)
    if trees:
        forest(p,cache,trees,ferns)
    p.finish(count,lights,moving,jump)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('case',choices=[*CASES,'forest'])
    ap.add_argument('out',type=Path)
    ap.add_argument('--cache',type=Path)
    ap.add_argument('--count',type=int,default=480)
    ap.add_argument('--jump',action='store_true')
    ap.add_argument('--instances',action='store_true',help='World-only shared mesh packet')
    a=ap.parse_args()
    if a.case!='fixture' and not a.cache:
        ap.error('supply --cache DIRECTORY for pinned Poly Haven inputs')
    build(a.out,a.case,a.cache,a.count,a.jump,a.instances)

def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def fetch(cache,manifest='sources.json'):
    cache.mkdir(parents=True,exist_ok=True)
    for url,sha in json.loads(Path(__file__).with_name(manifest).read_text()).items():
        dest=cache/Path(url).name
        if not dest.exists():
            import tempfile
            with tempfile.NamedTemporaryFile(dir=cache) as tmp:
                subprocess.run(['curl','-fsSL','--retry','2',url,'-o',tmp.name],check=True)
                if digest(Path(tmp.name))!=sha:
                    raise ValueError(f'changed download {url}')
                import os
                os.link(tmp.name,dest)
        if digest(dest)!=sha:
            raise ValueError(f'wrong cache bytes {dest}')

def plants(p,cache,key):
    # Only the hash-pinned Model exports. Their nodes are separate specimens.
    g=json.loads((cache/(key+'_1k.gltf')).read_text())
    buf=(cache/g['buffers'][0]['uri']).read_bytes()
    def read(i):
        a=g['accessors'][i]
        view=g['bufferViews'][a['bufferView']]
        width=dict(SCALAR=1,VEC2=2,VEC3=3)[a['type']]
        return np.frombuffer(buf,{5123:'<u2',5125:'<u4',5126:'<f4'}[a['componentType']],
                             a['count']*width,view.get('byteOffset',0)+a.get('byteOffset',0)).reshape(-1,width)
    def image(info):
        uri=g['images'][g['textures'][info['index']]['source']]['uri']
        return Path(uri).name
    mats=[]
    for m in g['materials']:
        mr=m['pbrMetallicRoughness']
        bc=mr['baseColorTexture']
        tex=image(bc)
        rough=image(mr['metallicRoughnessTexture'])
        normal=image(m['normalTexture'])
        mask=m.get('alphaMode') in ('MASK','BLEND')
        for f in [rough,normal]+([] if mask else [tex]):
            import shutil
            shutil.copyfile(cache/f,p.path/f)
        if mask:
            im=Image.open(cache/tex).convert('RGB')
            im.putalpha(Image.open(cache/tex.replace('_diff_1k.jpg','_alpha_1k.png')).convert('L'))
            tex=tex.replace('.jpg','.png')
            im.save(p.path/tex)
        mats.append((p.mat(m['name'],[1,1,1],1,texture=tex,mrTexture=rough,normal=normal,
                           cutoff=.5 if mask else -1),bc))
    for mesh in g['meshes']:
        pieces=[]
        for prim in mesh['primitives']:
            attrs=prim['attributes']
            mat,bc=mats[prim['material']]
            transform=bc.get('extensions',{}).get('KHR_texture_transform',{})
            uv=read(attrs['TEXCOORD_'+str(bc.get('texCoord',0))])
            uv=uv*transform.get('scale',[1,1])+transform.get('offset',[0,0])
            v=np.column_stack((read(attrs['POSITION']),read(attrs['NORMAL']),uv)).astype('f4')
            ix=read(prim['indices']).ravel().astype('i8')
            if ix.max()>=len(v) or not np.isfinite(v).all():
                raise ValueError('invalid plant')
            pieces.append((v,ix,mat))
        yield pieces

def forest(p,cache,trees,ferns):
    fetch(cache)
    def place(parts,x,z,a,scale):
        for v,ix,m in parts:
            if p.instances:
                p.place(v,ix,m,0,rot(a).T*scale,[x,-.02,z])
                continue
            w=v.copy()
            w[:,:3]=v[:,:3]@rot(a)*scale+[x,-.02,z]
            w[:,3:6]=v[:,3:6]@rot(a)
            p.add(w,ix,m)
    tree=next(plants(p,cache,'tree_small_02'))
    sites=[(-4,-1),(4,-2),(0,-7),(-5,4),(5,3),(-6,-6),(6,-7),(-3,-10),(4,-11),(8,0)]
    for j,(x,z) in enumerate(sites[:trees]):
        place(tree,x,z,j*2.4,1.35+.25*sin(j))
    del tree
    fern=list(plants(p,cache,'fern_02'))
    rng=np.random.default_rng(205)
    for j in range(ferns):
        x,z=rng.uniform([3.1,-8],[5.6,5])
        place(fern[j%4],x*(-1)**j,z,j*2.4,rng.uniform(1.1,2.15))

if __name__=='__main__':
    main()
