"""Trace a bounded transmitted branch across separated smooth dielectric walls."""
import argparse, json, sys
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmark'))
from hard import (glass, times, split, audit, external, routes, run, ref, np, need,
                  scratch, comparison)
from PIL import Image, ImageDraw

for k,opt in dict(two='--glass-interfaces 2', four='--glass-interfaces 4',
                  eight='--glass-interfaces 8', full='--ordered-landings --glass-interfaces 8').items():
    prefix='--hard-rays '+('' if k=='full' else '--ceiling-landings ')
    run.MODES[k]=routes[k]=prefix+opt

def fixture(exe,t,tir):
    # Parallel plate pair and a prism face above the critical angle. The
    # central ray meets finite patches well away from any missing side.
    v=[];idx=[];draws=[]
    def quad(x,z,nx,nz,mat=0):
        j=len(v)
        draws.append(dict(first=len(idx),count=6,material=mat,object=0))
        for a,b in ((-1,-1),(1,-1),(-1,1),(1,1)):
            v.append((x+.23*a*nz,.23*b,z-.23*a*nx,nx,0,nz,0,0))
        idx.extend(j+i for i in (0,1,2,2,1,3))
    quad(0,1,0,-1)
    if tir:
        k=.75**.5
        quad(0,2,-k,.5)
        quad(k,2.5,k,.5)
        quad(2*k,3,-k,-.5,1)
        crossings=2
    else:
        quad(0,2,0,1)
        quad(0,3,0,-1)
        quad(0,4,0,1)
        quad(0,5,0,-1,1)
        crossings=4
    t.mkdir()
    np.array(v,'<f4').tofile(t/'vertices.bin')
    np.array(idx,'<u4').tofile(t/'indices.bin')
    mat=[dict(base=[.8,1,1,1],roughness=.07,metallic=0,cutoff=-1,transmission=1,ior=1.5),
         dict(base=[1]*4,roughness=.6,metallic=0,cutoff=-1,emissive=[.4]*3)]
    (t/'scene.json').write_text(json.dumps(dict(draws=draws,materials=mat)))
    f=dict(eye=[0]*3,forward=[0,0,1],right=[1,0,0],up=[0,.5625,0],
           lights=[dict(position=[0,0,0],power=[0]*3)],ambient=[0]*3,tint=[1]*3,offsets=[[0]*3])
    (t/'frames.json').write_text(json.dumps([f]))
    expected=ref.display(.4*(.96*np.array([.8,1,1]))**crossings)
    for k in ('two','eight','full'):
        x=run.invoke(exe,t,k,1,0,t/k,[0])[0][1080,1920]
        target=0 if k=='two' else expected
        print('TIR' if tir else 'plates',k,x,target,flush=True)
        need(np.max(np.abs(x.astype(float)-target))<=1,'unexpected central transmission')

def physical(exe,d,t,plate):
    t.mkdir()
    g=external(d,t,'capture')
    for i in (0,31):
        v={}
        if i==0:v['Godot Fast']=np.stack([run.rgb(g/f'{j:06d}.png') for j in (0,1)])
        for name,k in [('Mapped O1','mapped'),('Hard rays, original','production'),('Two events','two'),
                       ('Four events','four'),('Eight events','eight'),('Exhaustive, eight','full')]:
            v[name]=np.stack(list(run.invoke(exe,d,k,2,i,t/f'{k}{i}',[i,i+1]).values()))
        cache=t/f'{i}.npy'
        ref.prepare(d,i,cache,spp=8,packet_basis=True)
        a,x,y=np.load(cache).astype('i2')
        for k,b in {**v,'split':a+(x-y)*.5}.items():
            e=b-a
            print('ERROR',i,k,run.pair_rms(e),run.pair_rms(e[:,900:1260,1680:2160]),
                  run.tile(e).max(),run.tile(e[1]-e[0]).max(),flush=True)
        if i==0 and plate:
            out=Image.new('RGB',(2400,660))
            v['Cycles, 16 paths']=a
            for j,k in enumerate(('Godot Fast','Mapped O1','Hard rays, original','Eight events','Cycles, 16 paths')):
                im=Image.fromarray(v[k][0].astype('u1'))
                ImageDraw.Draw(out).text((480*j+10,8),k,fill='white')
                out.paste(im.resize((480,270),Image.Resampling.LANCZOS),(480*j,30))
                out.paste(im.crop((1680,900,2160,1260)),(480*j,300))
            out.save(plate,quality=94)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--actions',nargs='+',default=['check','time','split','audit','physical'])
    p.add_argument('--plate',type=Path)
    p.add_argument('--godot',action='store_true',help='refresh timing only if prior control differs')
    a=p.parse_args()
    def work(t):
        build=t/'build'
        run.build(build)
        exe=build/'world'
        print('source',comparison.fingerprint(run.files(build)),flush=True)
        if 'check' in a.actions:
            fixture(exe,t/'plates',False)
            fixture(exe,t/'tir',True)
        if a.actions==['check']:return
        d=glass(t)
        need(np.isfinite(np.fromfile(d/'vertices.bin',dtype='<f4')).all(),'nonfinite imported vertices')
        print('packet',comparison.fingerprint(ref.inputs(d)),flush=True)
        keys=['production','two','four','eight','full']
        if 'time' in a.actions:times(exe,d,t,keys+(['godot'] if a.godot else []),3)
        elif a.godot:times(exe,d,t,['godot'],3)
        if 'split' in a.actions:split(exe,d,t,keys)
        if 'audit' in a.actions:
            routes['native']=routes['full']
            audit(exe,d,t,['eight'])
        if 'physical' in a.actions:physical(exe,d,t/'physical',a.plate)
    return scratch.managed(work)
if __name__=='__main__':sys.exit(main())
