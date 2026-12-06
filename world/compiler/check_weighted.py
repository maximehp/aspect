"""Independent ownership, interior-gradient and onward checks. Synthetic correctness only."""
from pathlib import Path
import argparse,json,subprocess,tempfile
import numpy as np
from PIL import Image

def patch(out,cut):
    # The centre probe sees exactly the foreground or background on +Z.
    # A moving blue curtain also shadows the green illumination of the red wall.
    verts=[];ids=[];draws=[];materials=[]
    def sheet(z,lo,hi,h,base,em):
        j=len(verts)
        draws.append(dict(first=len(ids),count=6,material=len(materials),object=0))
        materials.append(dict(base=[*base,1],emissive=em,roughness=.6,metallic=0,cutoff=-1))
        for y in (-h,h):
            for x in (lo,hi):verts.append([x,y,z,0,0,-1,0,0])
        ids.extend(j+k for k in (0,1,2,2,1,3))
    sheet(2,-2,2,2,[0,1,0],[1,0,0])
    sheet(1,-1,cut,1,[0,0,0],[0,0,1])
    sheet(-2,-2,2,2,[.6]*3,[0]*3)
    np.asarray(verts,'<f4').tofile(out/'vertices.bin')
    np.asarray(ids,'<u4').tofile(out/'indices.bin')
    (out/'scene.json').write_text(json.dumps(dict(draws=draws,materials=materials)))
    pose=dict(eye=[0,0,0],forward=[0,0,-1],right=[-1,0,0],up=[0,.5625,0],
              lights=[dict(position=[-.8,0,.1],power=[0,32,0])],
              ambient=[0,0,0],tint=[1]*3,offsets=[[0]*3])
    (out/'frames.json').write_text(json.dumps([pose]))

def response(x,y,cut):
    front=x<=cut
    # Exact second intersection of the segment from the wall to the point light.
    lit=(~front)&(-.8+.9*(2*x+.8)/1.9>cut)
    green=lit*.96*32*1.9/(np.pi*((2*x+.8)**2+(2*y)**2+1.9**2)**1.5)
    return np.stack([~front,green,front],axis=-1)

def integrate(cut,n):
    # Independently integrate n² piecewise constant cells or split real shadows
    # at their exact projected boundaries. dOmega*cos(theta)=dx dy / (1+x²+y²)^2.
    x,w=np.polynomial.legendre.leggauss(32)
    e=np.linspace(-1,1,n+1) if n else [-1,cut,((cut+.8)*1.9/.9-.8)/2,1]
    f=np.linspace(-1,1,n+1) if n else [-1,1]
    total=np.zeros(3)
    for l,r in zip(e,e[1:]):
        for b,t in zip(f,f[1:]):
            u,v=np.meshgrid((l+r+x*(r-l))/2,(b+t+x*(t-b))/2)
            J=np.outer(w,w)*(r-l)*(t-b)/(4*np.pi*(1+u*u+v*v)**2)
            L=response(np.array((l+r)/2),np.array((b+t)/2),cut) if n else response(u,v,cut)
            total+=(J[...,None]*L).sum((0,1))
    return total

def interior(cut,n):
    # Independent direct tensor quadrature of piecewise linear green response.
    # The diagonal passes through some sample centers. Bound either owner
    # separately in each row instead of assuming hardware triangle tie order.
    x,w=np.polynomial.legendre.leggauss(32)
    hi=lo=0.
    centers=(np.arange(n)+.5)*2/n-1
    for y in centers:
        z=response(centers,np.full(n,y),cut)[:,1]
        candidates=[]
        for above in (False,True):
            tri=(centers+y>=0) if above else (centers+y>0)
            total=0.
            for j,u in enumerate(centers):
                slope=0.
                if (0<j<n-1 and tri[j-1]==tri[j]==tri[j+1] and np.all(z[j-1:j+2]>0)):
                    a,b=np.diff(z[j-1:j+2])
                    if a*b>0:slope=np.sign(a)*min(abs(a),abs(b))
                J=1+(u+x/n)**2+(y+x[:,None]/n)**2
                total+=np.sum(np.outer(w,w)*(z[j]+slope*x/2)/(np.pi*n*n*J**2))
            candidates.append(total)
        lo+=min(candidates);hi+=max(candidates)
    return lo,hi

def leak(root,exe,z0):
    # A black baffle spanning the entire convex projection between parallel
    # red emitter and white receiver blocks every physical red path. Near the
    # receiver the shifted field read can still sample across that baffle.
    verts=[];ids=[];draws=[];materials=[]
    for z,base,em in [(z0,1,0),(z0+.5,0,0),(2,0,1)]+([(-2,0,0)] if z0>-2 else []):
        j=len(verts)
        for y in (-2,2):
            for x in (-2,2):verts.append([x,y,z,0,0,1,0,0])
        draws.append(dict(first=len(ids),count=6,material=len(materials),object=0))
        ids.extend(j+k for k in (0,1,2,2,1,3))
        materials.append(dict(base=[base]*3+[1],emissive=[em,0,0],roughness=.6,metallic=0,cutoff=-1))
    np.asarray(verts,'<f4').tofile(root/'vertices.bin')
    np.asarray(ids,'<u4').tofile(root/'indices.bin')
    (root/'scene.json').write_text(json.dumps(dict(draws=draws,materials=materials)))
    pose=dict(eye=[0,0,z0+.2],forward=[0,0,-1],right=[-1,0,0],up=[0,.5625,0],
              lights=[dict(position=[0,0,.1],power=[0,0,0])],
              ambient=[0,0,0],tint=[1]*3,offsets=[[0]*3])
    (root/'frames.json').write_text(json.dumps([pose]))
    for n,links in ((n,guard) for n in (3,12) for guard in ('none','links','receiver')):
        out=root/f'leak{z0}-{n}-{links}'
        subprocess.run([exe,'--legacy-packet','--scene',root/'scene.json','--out',out,'--auto','--reflect',
                        '--shadow-size','128','--capture','--optical-effort','1','--weighted','cell',
                        '--weighted-grid',str(n),'--ordered-landings']+(['--weighted-'+links] if links!='none' else []),check=True,stdout=subprocess.DEVNULL)
        with Image.open(out/'000000.png') as im:print('receiver',z0,'links',links,'baffle grid',n,'expected black, center',im.getpixel((1920,1080)))

def check(exe):
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)
        for idx,cut in enumerate((-.37,-.21)):
            patch(root,cut)
            def run(name,n,law,extra=()):
                out=root/f'{idx}-{name}-{n}-{law}'
                cmd=[exe,'--ordered-landings','--legacy-packet','--scene',root/'scene.json','--out',out,'--auto','--reflect',
                     '--shadow-size','128','--capture','--optical-effort',str(law),*extra]
                if name!='off':
                    cmd+=['--weighted',name,'--weighted-grid','3','--weighted-side',str(n),'--weighted-counts']
                subprocess.run(cmd,check=True,stdout=subprocess.DEVNULL)
                with Image.open(out/'000000.png') as im:
                    rgb=np.asarray(im.convert('RGB'))[900:1260,1600:2240].astype(int)
                field=None if name=='off' else np.fromfile(out/'weighted.f16','<f2').astype(float).reshape(6,3,3,3,4)
                return field,rgb
            exact=integrate(cut,0)
            print('continuous +Z',cut,exact)
            for n in (4,8):
                flat,_=run('flat',n,1)
                sampled=integrate(cut,n)
                assert np.max(np.abs(flat[4,1,1,1,:3]-sampled))<.0005
                cell,im=run('cell',n,1)
                print('side',n,'sampled',sampled,'affine',cell[4,1,1,1,:3],
                      'continuous residual',cell[4,1,1,1,:3]-exact)
                assert np.isfinite(cell).all() and not cell[...,3].any()
                lo,hi=interior(cut,n)
                assert lo-.0002<=cell[4,1,1,1,1]<=hi+.0002,(lo,hi,cell[4,1,1,1,1])
                if n==8:assert np.max(abs(cell-flat))>1.e-5
                for mode,law in [('jump',1),('sparse',1),('cell',0)]:
                    alt,rgb=run(mode,n,law)
                    assert np.max(abs(alt-cell))<.002 and np.max(abs(rgb-im))<=1
            _,off=run('off',0,1,['--bypass'])
            assert np.mean(im[...,0]-off[...,0])>1 and np.mean(im[...,2]-off[...,2])>1
            print('onward RGB mean change',(im-off).mean((0,1)))

        for z0 in (-2.,-1.2,-.8):leak(root,exe,z0)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('exe',type=Path)
    check(p.parse_args().exe.resolve())
