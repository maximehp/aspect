"""Independent analytic tube/frustum first contact, direct, shadow and reflected rays."""
import argparse,json,subprocess,tempfile
from pathlib import Path
import numpy as np
from PIL import Image
from radial import slabs,boundary,cylinder,profile

def hits(x,y,dx,z,sphere):
    if sphere:
        r,h=.52,.35
        A=(x*x+y*y)/r**2+1/h**2
        B=-dx*x/r**2-z/h**2
        C=dx*dx/r**2+z*z/h**2-1
        return np.where(B*B>A*C,(-B-np.sqrt(np.maximum(0,B*B-A*C)))/A,np.inf)
    # Outer radius .68 + .15 h and cylindrical bore .32 over heights 0..1.
    t=np.full(np.broadcast(x,y).shape,np.inf)
    for a,r in ((z,.68),(z+1,.83)):
        d=(a*x-dx)**2+(a*y)**2
        t=np.minimum(t,np.where((.32**2<=d)&(d<=r*r),a,np.inf))
    for k,r in ((.15,.68),(0.,.32)):
        c=r-k*z
        A=x*x+y*y-k*k;B=-dx*x-c*k;C=dx*dx-c*c
        det=B*B-A*C
        for s in (-1,1):
            with np.errstate(divide='ignore',invalid='ignore'):
                q=(-B+s*np.sqrt(det))/A
            t=np.minimum(t,np.where((q>=z)&(q<=z+1),q,np.inf))
    return t

def check(root,exe,mirror,sphere,leaves=False):
    tree=('cut',profile([(0,.68),(1,.83)]),cylinder(-.3,1.3,.32))
    bands=[b for b in boundary(list(slabs(tree))) if max(b[1],b[3])>0 and b[:2]!=b[2:]]
    body=dict(center=[0,0,-1 if mirror else 2],u=[1,0,0],v=[0,-1 if mirror else 1,0],
              material=0,object=1,bands=bands)
    if sphere:
        body.pop('bands')
        body['spheroids']=[[0,.52,.35,0]]
    mats=[dict(base=[0,0,0,1],metallic=0,roughness=.6,cutoff=-1,emissive=[1,0,0]),
          dict(base=[1]*4,metallic=1,roughness=.1,cutoff=-1)]
    scene=dict(turns=[body],materials=mats,turnLeaves=leaves)
    if mirror:
        scene.update(draws=[dict(first=0,count=6,object=0,material=1)])
        np.array([[x,y,2,0,0,-1,0,0] for y in (-4,4) for x in (-4,4)],'<f4').tofile(root/'vertices.bin')
        np.array([0,1,2,2,1,3],'<u4').tofile(root/'indices.bin')
    offsets=(0,.375)
    frames=[dict(eye=[0]*3,forward=[0,0,1],right=[1,0,0],up=[0,.5625,0],
                 lights=[dict(position=[0]*3,power=[0]*3)],ambient=[0]*3,tint=[1]*3,
                 offsets=[[0]*3,[dx,0,0]]) for dx in offsets]
    (root/'scene.json').write_text(json.dumps(scene))
    (root/'frames.json').write_text(json.dumps(frames))
    out=root/(('mirror' if mirror else 'eye')+str(sphere))
    subprocess.run([str(exe),'--auto','--layered','--query-landings','--reflect','--shadow-size','128',
                    '--capture','--save-depth','--legacy-packet','--scene',root/'scene.json','--out',out],check=True,stdout=subprocess.DEVNULL)
    for i,dx in enumerate(offsets):
        if not mirror:
            z=np.fromfile(out/f'{i:06}.depth','<f4').reshape(6,128,128)[4]
            u=(np.arange(128)+.5)/64-1
            pred=.02/hits(u,-u[:,None],dx,2,sphere)
            if not np.allclose(z,pred,atol=1e-6,rtol=1e-5):raise ValueError(('depth',np.max(abs(z-pred))))
        im=np.asarray(Image.open(out/f'{i:06}.png'))[:,:,0]>0
        x=(np.arange(3840)+.5)/1920-1
        errors=away=0
        for row in range(0,2160,64):
            actual=im[row:row+64]
            y=(1080-row-np.arange(len(actual))[:,None]-.5)/1920
            z=4.9997 if mirror else 2.
            wrong=actual!=np.isfinite(hits(x,y,dx,z,sphere))
            errors+=wrong.sum()
            if wrong.any():
                a,b=np.where(wrong)
                xx=x[b];yy=y[a,0]
                stable=np.ones(len(a),bool)
                for shift in (-2e-6,2e-6):
                    for q in (hits(xx+shift,yy,dx,z,sphere),hits(xx,yy+shift,dx,z,sphere)):
                        stable&=actual[a,b]!=np.isfinite(q)
                away+=stable.sum()
        print('spheroid',sphere,'mirror',mirror,'shift',dx,'errors',errors,'stable errors',away)
        if away:raise ValueError('interior owner failure')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('exe',type=Path)
    p.add_argument('--leaves',action='store_true')
    args=p.parse_args()
    with tempfile.TemporaryDirectory() as d:
        for mirror in (False,True):
            for sphere in (False,True):check(Path(d),args.exe.resolve(),mirror,sphere,args.leaves)
