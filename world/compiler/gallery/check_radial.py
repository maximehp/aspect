"""Isolated shape checks. Every oriented edge cancels after welding positions."""
import numpy as np
import foundry as f
from radial import profile,cylinder,revolve,slabs

def signed_volume(v,tri):
    p,t=np.unique(v[:,:3],axis=0,return_inverse=True)
    t=t.reshape(-1)[tri]
    edges=np.stack([t,np.roll(t,-1,axis=1)],-1).reshape(-1,2)
    key,count=np.unique(np.sort(edges,axis=1),axis=0,return_counts=True)
    assert (count==2).all() and len(np.unique(edges,axis=0))==len(edges)
    a,b,c=p[t].astype(float).transpose(1,0,2)
    return (a*np.cross(b,c)).sum()/6

def check():
    a=profile([(0,.5),(1,1.5)])
    b=cylinder(0,1,1)
    for op,target in [('union',np.pi*(.5+(1+1.5+2.25)/6)),
                      ('meet',np.pi*((.25+.5+1)/6+.5))]:
        v,t=revolve((op,a,b),f.Z,f.X,f.Y,1e-4)
        assert abs(signed_volume(v,t)-target)<.001
    tube=('cut',cylinder(-1,1,1),cylinder(-2,2,.5))
    assert abs(signed_volume(*revolve(tube,f.X,f.Z,f.Y,1e-4))-1.5*np.pi)<.001
    seen=set()
    for tree,p,u,w,*_ in f.assemblies():
        if id(tree) not in seen:
            assert signed_volume(*revolve(tree,p,u,w,.00035))>0
            seen.add(id(tree))
    print('Closed oriented prototypes',len(seen))




def grazing(exe):
    """Two exactly touching domains, one thinner than the opaque admission guard."""
    import tempfile,subprocess,json
    from pathlib import Path
    from PIL import Image
    with tempfile.TemporaryDirectory() as td:
        d=Path(td)
        # Tilt by 82 degrees. The two touching rims share an affine plane.
        a=np.deg2rad(82)
        u=np.array([1.5,0.,0.])
        v=np.array([0.,np.cos(a),np.sin(a)])
        r=.997
        shapes=[dict(center=[0,0,3],u=list(u),v=list(v),inner=r,material=0,object=0,interiorSides=32),
                dict(center=[0,0,3],u=list(r*u),v=list(r*v),material=1,object=0,interiorSides=32)]
        mats=[dict(base=[1]*4,metallic=0,roughness=1,cutoff=-1,emissive=c)
              for c in ([1,0,0],[0,1,0])]
        (d/'scene.json').write_text(json.dumps(dict(materials=mats,ellipses=shapes,firstLandings=True)))
        frames=[dict(eye=[0]*3,forward=[0,0,1],right=[1,0,0],up=[0,.5625,0],ambient=[0]*3,
                     lights=[dict(position=[0]*3,power=[0]*3)],tint=[1]*3,offsets=[[dx,0,0]])
                for dx in [0,.25]]
        (d/'frames.json').write_text(json.dumps(frames))
        subprocess.run([exe,'--legacy-packet','--scene',d/'scene.json','--out',d/'frames','--count','2','--capture',
                        '--layered','--ray-donors','--query-landings'],check=True,stdout=subprocess.DEVNULL)
        x=(np.arange(3840)+.5-1920)/1920
        for i in range(2):
            rgb=np.asarray(Image.open(d/'frames'/f'{i:06d}.png').convert('RGB'))
            total=away=thin=0
            for row in range(0,2160,64):
                c=rgb[row:row+64]
                y=(1080-row-np.arange(len(c))[:,None]-.5)/1920
                t=3/(1-y*np.tan(a))
                rad=np.hypot((x*t-frames[i]['offsets'][0][0])/1.5,y*t/np.cos(a))
                expect=np.where((t>0)&(rad<=1),np.where(rad>=r,1,2),0)
                got=(c[:,:,0]>0)+2*(c[:,:,1]>0)
                bad=expect!=got
                total+=bad.sum()
                thin+=(expect==1).sum()
                away+=(bad&(np.abs(rad-1)>1e-4)&(np.abs(rad-r)>1e-4)).sum()
            print('grazing pose, thin samples, all differences, outside boundary band',i,thin,total,away)
            if thin==0 or away:raise ValueError('grazing support failure')

if __name__=='__main__':
    import sys
    check()
    if len(sys.argv)>1:grazing(sys.argv[1])
