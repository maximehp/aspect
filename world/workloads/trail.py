"""A walk through a wooded ravine. Standard World geometry and pose records only."""
from math import sin,cos,pi
import numpy as np
from PIL import Image

def centre(z):
    return 1.55*np.sin(.36*z+.4)+.45*np.sin(.77*z)

def height(x,z):
    d=np.abs(x-centre(z))
    bank=np.maximum(0,d-.68)
    rise=np.maximum(0,-z-7)
    side=.38+(.14*np.sin(.58*z+x*.24)+.08*np.sin(1.25*x-z*.37))/(1+.06*bank**2)
    return (.14*np.sin(z*.61)+.05*np.cos(x*2+z)+side*bank**1.12/(1+.075*bank)+
            .035*rise**1.65+.025*np.sin(6*x+z)*np.cos(4*z-x))

def ground_map(cache,channel,grain):
    # Blend two scanned surfaces across an irregular trail edge. All channels
    # share the same mask. A 12.6 m repeat keeps the next trail beyond the banks.
    mode='L' if channel=='disp' else 'RGB'
    def source(name):
        return np.asarray(Image.open(cache/f'{name}_{channel}_1k.jpg').convert(mode))
    soil=source('forest_ground_04')
    leaves=source('forest_leaves_03')
    out=np.empty((1024,4096)+soil.shape[2:],np.uint8)
    u=np.arange(4096)[None,:]
    x=(u-2048)*3.15/1024
    for start in range(0,1024,64):
        v=np.arange(start,start+64)[:,None]
        t=v*2*pi/1024
        edge=.68+.14*np.sin(t*2+3*x)+.09*np.cos(5*t-6*x)+.055*np.sin(17*t+23*x)
        a=soil[v,u%1024].astype('f4')
        b=leaves[v,u%1024].astype('f4')
        # The mask itself is evaluated from the same leaf colour in every map.
        mix=np.clip(.5+2.6*(np.abs(x)-edge)+(grain[v,u%1024].astype(float)-65)/70,0,1)
        if mode=='RGB':
            mix=mix[...,None]
        out[start:start+64]=np.rint(a+(b-a)*mix).astype('uint8')
    return out

def terrain(p,cache):
    grain=np.asarray(Image.open(cache/'forest_leaves_03_diff_1k.jpg').convert('L'))
    names=[]
    for k in ('diff','nor_gl','arm'):
        f='trail_'+k+'.jpg'
        Image.fromarray(ground_map(cache,k,grain)).save(p.path/f,quality=96,subsampling=0)
        names.append(f)
    m=p.mat('leaf litter',[1,1,1],1,texture=names[0],normal=names[1],mrTexture=names[2])
    z,x=np.mgrid[-29:13:601j,-21:21:601j]
    uv=np.stack([.5+(x-centre(z)+.12*np.sin(z*1.3))/12.6,
                 (z+.15*np.cos(x*.9)+.05*np.sin(z*1.75+x))/3.15],2)
    disp=ground_map(cache,'disp',grain)/255
    u,v=np.moveaxis(uv%1,2,0)
    h=height(x,z)+.075*(disp[(v*disp.shape[0]).astype(int),(u*disp.shape[1]).astype(int)]-.5)
    dz,dx=np.gradient(h,.07)
    n=np.stack([-dx,np.ones_like(x),-dz],2)
    n/=np.linalg.norm(n,axis=2,keepdims=True)
    verts=np.concatenate([np.stack([x,h,z],2),n,uv],2)
    w=x.shape[1]
    idx=np.arange(x.size).reshape(x.shape)[:-1,:-1].reshape(-1,1)+[0,w,w+1,0,w+1,1]
    p.add(verts.reshape(-1,8),idx,m)

def frame(i,jump,unit):
    t=((137*i)%480 if jump else i)*2*pi/480
    z=4.6+2.9*cos(t+.85)
    eye=np.array([centre(z)+.13*sin(2*t),height(centre(z),z)+1.02+.026*sin(12*t),z])
    look=z-4.8
    target=np.array([centre(look)*.78+.25*sin(t),height(centre(look),look)+1.02,look])
    f=unit(target-eye)
    r=unit(np.cross(f,[0,1,0]))*.76
    up=np.cross(r,f)*9/16
    lights=[dict(position=[-6+.65*sin(t),10.8,1.6+.7*cos(t)],power=[1350,1040+30*sin(2*t),680]),
            dict(position=[3.5,6.4,-5+.65*sin(1.3*t)],power=[148,156,124+12*cos(2*t)])]
    offsets=[[0,0,0]]+[[.031*sin(3*t+j),.004*cos(5*t+j),.019*cos(4*t+2*j)] for j in range(32)]+[[0,0,0]]
    return dict(eye=eye.tolist(),forward=f.tolist(),right=r.tolist(),up=up.tolist(),
                light=lights[0]['position'],light2=lights[1]['position'],power=lights[0]['power'],
                power2=lights[1]['power'],lights=lights,ambient=[.13,.18,.26],
                tint=[.97+.025*sin(2*t),.99,.96+.03*cos(3*t)],offsets=offsets)

def build(p,cache,count,jump,api):
    api.fetch(cache)
    api.fetch(cache,'trail-sources.json')
    terrain(p,cache)
    rng=np.random.default_rng(7205)
    def place(parts,x,z,angle,scale,sink=0,obj=0):
        rotation=api.rot(angle)
        for v,ix,m in parts:
            if p.instances:
                p.place(v,ix,m,obj,rotation.T*scale,[x,height(x,z)-sink,z])
                continue
            w=v.copy()
            w[:,:3]=v[:,:3]@rotation*scale+[x,height(x,z)-sink,z]
            w[:,3:6]=v[:,3:6]@rotation
            p.add(w,ix,m,obj)
    tree=next(api.plants(p,cache,'tree_small_02'))
    for j,(z,side) in enumerate([(5.4,-2.15),(3.4,2.38),(.6,-2.4),(-1.6,2.3),
                                 (-4.4,-2.5),(-6,2.4),(-8.1,-2.4),(-9.7,1.9),(-12,0),(7.5,2.9),(-4,6.2),(-9,6),(-7,-6)]):
        place(tree,centre(z)+side,z,2.4*j,1.28+.27*sin(j*4),.14)
    del tree
    rocks=list(api.plants(p,cache,'rock_moss_set_01'))
    for j in range(190):
        z=rng.uniform(-16,10)
        side=(-1)**j
        size=rng.uniform(.15,.68)
        x=centre(z)+side*rng.uniform(1.3+size,7)
        place(rocks[j%6],x,z,j*2.4,size,.34*size)
    for j in range(270):
        z=rng.uniform(-10,9)
        x=centre(z)+rng.uniform(-1.45,1.45)
        place(rocks[j%6],x,z,j*2.4,rng.uniform(.018,.085),.012)
    shrubs=list(api.plants(p,cache,'shrub_02'))
    for j in range(155):
        z=rng.uniform(-19,11)
        x=centre(z)+(-1)**j*rng.uniform(1.75,7.7)
        place(shrubs[j%4],x,z,j*2.4,rng.uniform(.65,1.58),.12,33)
    edge=np.random.default_rng(7221)
    for j in range(175):
        z=edge.uniform(-21,6)
        x=centre(z)+(-1)**j*edge.uniform(5.3,12)
        place(shrubs[j%4],x,z,j*2.4,edge.uniform(1.7,3.7),.32,33)
    sorrel=list(api.plants(p,cache,'shrub_sorrel_01'))
    # Batch static ground cover to avoid thousands of tiny object records.
    for group in range(40):
        vv,ii=[],[]
        count_v=0
        for j in range(50):
            (v,ix,m),=sorrel[(group+j)%len(sorrel)]
            z=rng.uniform(-8,9)
            x=centre(z)+(-1)**j*rng.uniform(.52,2.3)
            rotation=api.rot(j*2.4)
            w=v.copy()
            w[:,:3]=v[:,:3]@rotation*rng.uniform(1.1,2.9)+[x,height(x,z)-.008,z]
            w[:,3:6]=v[:,3:6]@rotation
            vv.append(w)
            ii.append(ix+count_v)
            count_v+=len(v)
        p.add(np.concatenate(vv),np.concatenate(ii),m,33)
    fern=list(api.plants(p,cache,'fern_02'))
    for j in range(550):
        z=rng.uniform(-2,7) if j<32 else rng.uniform(-17,11)
        side=(-1)**j
        x=centre(z)+side*rng.uniform(.85,1.75 if j<32 else 5.7)
        place(fern[j%4],x,z,j*2.4,rng.uniform(.7,1.85),.025,j+1 if j<32 else 0)
    p.finish(count,2,32,jump,frames=[frame(i,jump,api.unit) for i in range(count)])
