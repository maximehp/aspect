"""Meridian, an orrery inside a tidal observatory. All dimensions in metres."""
import argparse,json
from pathlib import Path
from math import sin,cos,pi,tau
import numpy as np

X,Y,Z=np.eye(3)
def unit(x): return x/np.linalg.norm(x)
def turn(u,v,t): return cos(t)*u+sin(t)*v,cos(t)*v-sin(t)*u

def finishes(d):
    # Reproducible chased metal, mottled enamel and gently corrugated water.
    from PIL import Image
    rng=np.random.default_rng(468)
    n=1024
    def noise(a,b):
        return np.asarray(Image.fromarray(rng.standard_normal((a,b)).astype('f4')).resize((n,n),Image.Resampling.BICUBIC))
    def save(name,x):
        Image.fromarray(np.uint8(np.clip(x*255,0,255))).save(d/(name+'.png'))
    cloud=sum(noise(k,k)/i**.6 for i,k in enumerate((6,24,96,240,640),1))
    save('stone',np.repeat((.8+.14*cloud+.04*noise(n,n))[:,:,None],3,2))
    save('metal',np.repeat((.84+.10*cloud+.08*noise(960,19))[:,:,None],3,2))
    y,x=np.mgrid[0:n,0:n]/n
    z=4*np.sin(270*y+2*np.sin(39*x)+cloud)+noise(130,20)*5+noise(410,60)
    dy,dx=np.gradient(z)
    v=np.stack([.012*dx,.008*dy,np.ones_like(dx)],2)
    save('ripple',.5+.5*v/np.linalg.norm(v,axis=2,keepdims=True))

def observatory(sides=20):
    materials=[]; domains=[]
    def mat(rgb,m=0,r=.43,e=(0,0,0)):
        materials.append(dict(base=[*rgb,1],metallic=m,roughness=r,cutoff=-1,emissive=e))
        return len(materials)-1
    limestone=mat([.56,.38,.23])
    basalt=mat([.027,.052,.078])
    jade=mat([.033,.24,.23])
    brass=mat([.84,.47,.15],.36,.28)
    bronze=mat([.36,.11,.032],.42,.36)
    gold=mat([1,.67,.23],.35,.27,[.12,.045,.005])
    lamp=mat([.95,.54,.14],e=[4,1.3,.21])
    ice=mat([.15,.38,.46],e=[.11,.62,1.1])
    sun=mat([1,.79,.42],e=[8,4.5,1.8])
    pool=mat([.38,.52,.64],.94,.13)
    for m in (limestone,basalt,jade): materials[m]['texture']='stone.png'
    for m in (brass,bronze,gold): materials[m]['texture']='metal.png'
    materials[pool]['normal']='ripple.png'
    def disc(p,u,v,m,h=0,g=0):
        domains.append(dict(center=list(p),u=list(u),v=list(v),material=m,inner=h,object=g,carrierSides=sides if h>=.65 else 0))
    def xy(p,r,m,h=0,g=0):disc(p,r*X,r*Y,m,h,g)
    def flat(p,r,m,h=0,g=0):disc(p,r*X,-r*Z,m,h,g)

    # A dark pool and an inlaid dial. The surrounding stone overlaps only below.
    flat(-.012*Y,24,basalt)
    flat(Y*0,6.2,pool)
    for k,r in enumerate([6.25,6.4,6.55,6.62,7.2,7.25]):
        flat(Y*.004,r,brass if k!=2 else lamp,1-(.06 if k==0 else .018)/r)
    for j in range(96):
        a,b=turn(X,Z,j*tau/96)
        disc(6.9*a+.006*Y,(.16 if j%4==0 else .06)*a,.016*b,brass)
    # Receding arches, with the sides joined by round enamel windows.
    for i,z in enumerate([6.8,3.2,-.4,-4,-7.6,-11.2]):
        p=.15*Y+z*Z
        for dz,r,w,m in [(-.2,6.16,.68,basalt),(-.07,6.05,.49,limestone),
                         (.01,5.95,.29,jade),(.027,5.99,.042,brass),
                         (.03,5.71,.035,gold),(.04,5.56,.026,lamp)]:
            xy(p+dz*Z,r,m,1-w/r)
        for j in range(39):
            a,b=turn(X,Y,(j+1)*pi/40)
            disc(p+5.81*a+.05*Z,.056*a,.056*b,gold)
        for side in [-1,1]:
            q=side*5.9*X+2.12*Y+(z-1.8)*Z
            for dx,r,m,h in [(0,3.8,basalt,0),(.03,1.61,brass,.94),(.05,1.45,jade,0),
                             (.08,1.29,ice,.98),(.1,.45,lamp,0)]:
                disc(q-side*dx*X,r*Z,r*1.32*Y,m,h)
            for j in range(12):
                a,b=turn(Z,Y,j*tau/12)
                disc(q-side*.12*X+.83*a,.48*a,.158*b,brass,.82)
        # Faceted fluting and stepped bases around the piers.
        for side in [-1,1]:
            q=side*4.78*X+z*Z
            for j in range(14):
                a,b=turn(X,Z,j*tau/14)
                disc(q+.28*a+1.6*Y,.078*b,1.84*Y,brass if j%3==0 else limestone)
            for j in range(7):
                flat(q+(.045+j*.053)*Y,.49-j*.022,bronze if j%2 else gold)
            for j in range(5):
                flat(q+(2.91+j*.048)*Y,.35+j*.02,brass if j%2 else jade)
            xy(q+3.12*Y+.29*Z,.069,lamp)
    # Rose window, radial copper fins and luminous glass.
    p=3*Y-13*Z
    xy(p,12,basalt)
    for r,h,m,d in [(4.9,.97,gold,.01),(4.61,.988,lamp,.02),(4.48,0,jade,.03),
                     (3.86,.99,ice,.05),(3.02,.97,brass,.06),(2.8,0,basalt,.07)]:
        xy(p+d*Z,r,m,h)
    for j in range(48):
        a,b=turn(X,Y,j*tau/48)
        disc(p+3.65*a+.09*Z,.78*a,.113*b,ice if j%2 else lamp)
        disc(p+3.65*a+.11*Z,.82*a,.154*b,brass,.9)
    # Hanging armillary. Oblique great circles, a dial, and fluted petals
    # sweep out a twisted crown. The suspended bodies translate independently.
    c=2.66*Y
    for i,(tilt,yaw,r) in enumerate([(0,.16,2.16),(.84,1.06,2.29),(-.9,1.24,2.19),(.32,1.46,2.37)]):
        a,b=turn(X,Y,tilt); b=b*cos(yaw)+Z*sin(yaw)
        g=i+1
        disc(c,r*a,r*b,brass,.978,g)
        disc(c,(r-.09)*a,(r-.09)*b,lamp,.995,g)
        for j in range(36 if i else 96):
            f,h=turn(a,b,j*tau/(36 if i else 96))
            disc(c+(r+.07)*f,(.088 if j%4==0 else .033)*f,.012*h,gold,0,g)
    for j in range(32):
        a,b=turn(X,Y,j*tau/32)
        u=.58*a+.27*Z+.13*b
        v=.19*b-.14*Z
        disc(c+1.15*a,u,v,gold if j%2 else bronze,.80,5)
        disc(c+1.15*a,.70*u,.55*v,jade,0,5)
    xy(c+.34*Z,.69,brass,.91,5)
    xy(c+.37*Z,.58,sun,0,5)
    xy(c+.40*Z,.465,bronze,.97,5)
    for j in range(48):
        a,b=turn(X,Y,j*tau/48)
        disc(c+.42*Z+.505*a,(.047 if j%4==0 else .022)*a,.007*b,bronze,0,5)
    # A displaced dark lunar face transits the glowing dial.
    xy(c+.46*Z,.37,basalt,0,12)
    xy(c+.47*Z,.376,gold,.987,12)
    for j in range(6):
        g=j+6
        xy(c+.78*Z,.185,ice if j%2 else lamp,0,g)
        xy(c+.78*Z,.235,brass,.95,g)
        xy(c+.79*Z,.15,basalt,.92,g)
    return dict(materials=materials,ellipses=domains)

def pose(j):
    t=tau*j/240
    eye=np.array([2.15*cos(t),1.34+.48*sin(t),8.15+.86*cos(t+.9)])
    f=unit(1.95*Y-eye)
    r=unit(np.cross(f,Y));u=np.cross(r,f)
    offsets=[[0,0,0]]+[[0,.10*sin(2*t+i),.12*sin(t+2*i)] for i in range(5)]
    offsets+=[[1.82*cos(t+i*tau/6),1.82*sin(t+i*tau/6),.34*cos(2*t+i)] for i in range(6)]
    offsets+=[[.31*cos(t),.12*sin(t),0]]
    lights=[dict(position=[2.5*cos(t),4.8,3.3],power=[33,18+4*sin(t),7]),
            dict(position=[-3,2+sin(t),-1],power=[5,21,35]),
            dict(position=[1.8*sin(t),3,-6.7],power=[23,15,7])]
    return dict(eye=list(eye),forward=list(f),right=list(.77*r),up=list(.77*9/16*u),
                lights=lights,ambient=[.014,.022,.043],tint=[1,.94+.05*cos(t),.91+.06*sin(t)],offsets=offsets)

def segments(u,w,sag):
    radius=np.linalg.norm([u,w],ord=2)
    return max(8,int(np.ceil(pi/np.arccos(max(-1,1-sag/radius)))))

def mesh(s,n,d):
    if 0<n<3: raise ValueError('need three or more segments')
    fixed=n
    verts=indices=0;draws=[]
    with (d/'vertices.bin').open('wb') as v,(d/'indices.bin').open('wb') as ix:
        for b in s['ellipses']:
            u,w=np.array([b['u'],b['v']])
            n=fixed if fixed>0 else segments(u,w,-fixed*1e-6)
            a=np.arange(n)*tau/n
            outer=np.stack([np.cos(a),np.sin(a)],1)
            i=np.arange(n);j=(i+1)%n
            disk=np.stack([i,j,np.full(n,n)],1)
            ring=np.concatenate([np.stack([i,j,i+n],1),np.stack([i+n,j,j+n],1)])
            h=b['inner']
            xy=np.vstack([outer,h*outer if h else [[0,0]]])
            p=b['center']+xy@np.array([u,w])
            normal=np.broadcast_to(unit(np.cross(u,w)),p.shape)
            np.hstack([p,normal,.5*(1+xy)]).astype('<f4').tofile(v)
            ids=ring if h else disk
            (verts+ids).astype('<u4').tofile(ix)
            draws.append(dict(first=indices,count=ids.size,object=b['object'],material=b['material']))
            indices+=ids.size;verts+=len(xy)
    return dict(materials=s['materials'],draws=draws)

def make(d,n=0,sides=20):
    d.mkdir(parents=True,exist_ok=False)
    finishes(d)
    s=observatory(sides)
    if n:s=mesh(s,n,d)
    (d/'scene.json').write_text(json.dumps(s))
    (d/'frames.json').write_text(json.dumps([pose(i) for i in range(240)]))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('destination',type=Path)
    p.add_argument('--segments',type=int,default=0,help='positive for fixed count, negative for maximum sagitta in micrometres')
    p.add_argument("--carriers",type=int,default=20)
    a=p.parse_args()
    make(a.destination,a.segments,a.carriers)
