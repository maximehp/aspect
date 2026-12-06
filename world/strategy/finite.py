"""Moving spherical emitters. Native direct-light comparisons use disposable scratch."""
import argparse,json,math,os,re,shutil,struct,subprocess,sys,tempfile
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmark'))
import common,comparison,run,scratch
from run import np,need
from PIL import Image,ImageDraw,ImageFont
source=run.W/'assets/town_view'
ids=(0,1,31,32)
def log(*a):print(*a,flush=True)
def rms(x):return float(np.mean(np.square(x.astype('f8')))**.5)
def prepare(d):
    for name in ('point','sphere'):
        p=d/name;p.mkdir()
        for f in run.inputs(source):
            if f!='frames.json':
                (p/f).parent.mkdir(parents=True,exist_ok=True)
                shutil.copy2(source/f,p/f)
        fs=run.load(source/'frames.json')
        for i,f in enumerate(fs):
            f['ambient']=[0]*3
            f['lights']=[dict(position=f['light'+s],power=f['power'+s],
                radius=(.78+.19*math.sin(i*.19+j)) if name=='sphere' else 0) for j,s in enumerate(('','2'))]
        (p/'frames.json').write_text(json.dumps(fs))
    run.MODES['point']='--hard-rays --ordered-landings --bypass'
    for n in (4,16,64):
        for k in ('ray','proof'):
            run.MODES[k+str(n)]=run.MODES['point']+f' --emitter-samples {n}'+(' --emitter-shared' if k=='proof' else '')
def packet(d,k):return d/('point' if k in ('point','godot') else 'sphere')
def godot(d,path,capture):
    os.environ.setdefault('GODOT',str(Path.home()/'Library/Caches/Aspect/Godot-4.7.2/Godot.app/Contents/MacOS/Godot'))
    cmd=[sys.executable,run.W/'third-party/run.py' ,d/'point','fast','capture' if capture else 'rate',path]
    if capture:cmd+=['--poses','0,1,31,32','--save','0,1,31,32']
    with tempfile.TemporaryFile('w+t') as f:
        if subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT).returncode:
            f.seek(0);raise RuntimeError(f.read()[-3000:])
    r=run.load(path/'receipt.json')
    if not capture:log('Godot',r['timing']['interval'],r['timing']['hz'],r['power_before'],r['power_after'])
def timing(e,d):
    for k in ('ray16','proof16'):run.MODES[k+'owner']=run.MODES[k]+' --camera-owner'
    modes=('point','ray4','ray16','proof16','ray16owner','proof16owner','godot')
    for j,seq in enumerate((modes,modes[::-1])):
        for k in seq:
            path=d/(k+str(j))
            if k=='godot':godot(d,path,False);continue
            q=run.invoke(e,packet(d,k),k,64,0,path)
            rows=run.read(path/'frames.csv')
            dt=np.diff([float(rows[0]['begin_us'])]+[float(r['done_us']) for r in rows])/1000
            log(k,'ms fps tails GPU first Metal RSS power',dt.mean(),1000/dt.mean(),np.percentile(dt,[95,99]),q['gpu'],q['launch_first'],q['metal'],q['rss'],q['power'])
    for k in modes[:-1]:log('split',k,run.power(),common.split(e,packet(d,k),None,k,8,d/('split'+k)),run.power())
def audit(e,d):
    # A zero-radius pose in a mixed sequence shares the compiled shader.
    # Hold return disabled to isolate direct point equivalence.
    fs=run.load(d/'sphere/frames.json')
    fs[0]=run.load(d/'point/frames.json')[0]
    path=d/'mixed.json';path.write_text(json.dumps(fs))
    a=run.invoke(e,d/'point','point',1,0,d/'plain', [0])[0]
    b=run.invoke(e,d/'sphere','point',1,0,d/'mixed',[0],frames=path)[0]
    need(np.array_equal(a,b),'point changed in mixed sequence')
    bad=subprocess.run([e,'--mapped-o1','--scene',d/'sphere/scene.json','--out',d/'bad','--count','1'],
                       stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    need(bad.returncode and 'positive light radius requires hard rays' in bad.stdout,'radius silently ignored')
    for j in ids:
        out=subprocess.check_output([e,*run.MODES['proof16'].split(),'--beam-audit','--scene',d/'sphere/scene.json','--out',d/f'a{j}','--start',str(j),'--count','1'],text=True)
        a=[int(re.search(rf' b{i}=(\d+)',out)[1]) for i in range(20,24)]
        log('audit',j,a);need(a[-1]==0,'blocker false positive')
    fs=run.load(d/'sphere/frames.json')
    for f,original in zip(fs,run.load(source/'frames.json')):f['ambient']=original['ambient']
    path=d/'onward.json';path.write_text(json.dumps(fs))
    for k in ('full','shared'):
        run.MODES[k]='--hard-rays --ordered-landings --surface-bounce 4 --donor-sky --emitter-samples 4'+(' --emitter-shared' if k=='shared' else '')
        q=run.invoke(e,d/'sphere',k,8,0,d/(k+'clock'),frames=path)
        log('onward eight states',k,q['mean'],q['fps'],q['power'])
        a=run.invoke(e,d/'sphere',k,1,0,d/k,[0],frames=path)[0]
        if k=='full':control=a
        else:
            log('onward peak',abs(a.astype(int)-control).max())
            need(np.array_equal(a,control),'receiver bounce mismatch')
    for glass in (0,1):secondary(e,d/('glass' if glass else 'mirror'),glass)

def secondary(e,d,glass):
    # The red sheet is visible only through a mirror or transmitting sheet.
    # A moving shutter covers the source at the red sheet, away from eye rays.
    d.mkdir()
    target,lamp,front=(4,2.5,2) if glass else (-2,0,4)
    v=[];ix=[];draws=[]
    for m,(z,x0,x1) in enumerate([(target,-10,10),(front,-10,10),((target+lamp)*.5,1,4)]):
        j=len(v)
        v.extend((x,y,z,0,0,1 if not glass and m==0 else -1,0,0)
                 for y in (-10,10) for x in (x0,x1))
        draws.append(dict(first=len(ix),count=6,material=m,object=m))
        ids=(0,1,2,2,1,3) if not glass and m==0 else (0,2,1,2,3,1)
        ix.extend(j+i for i in ids)
    (d/'vertices.bin').write_bytes(b''.join(struct.pack('<8f',*p) for p in v))
    (d/'indices.bin').write_bytes(struct.pack(f'<{len(ix)}I',*ix))
    materials=[dict(base=[1,int(i!=0),int(i!=0),1],roughness=.55,metallic=int(i==1 and not glass),
                    transmission=int(i==1 and glass),cutoff=-1,emissive=[0]*3) for i in range(3)]
    (d/'scene.json').write_text(json.dumps(dict(materials=materials,draws=draws)))
    fs=[dict(eye=[0,0,0],forward=[0,0,1],right=[1,0,0],up=[0,.5625,0],tint=[1]*3,ambient=[0]*3,
             lights=[dict(position=[4,0,lamp],radius=.35,power=[10]*3)],offsets=[[0,0,0],[0,0,0],[x,0,0]]) for x in (0,30,0)]
    (d/'frames.json').write_text(json.dumps(fs))
    for k in ('ray4','proof4'):
        q=run.invoke(e,d,k,3,0,d/k,range(3))
        centre=np.stack([q[i][1078:1082,1918:1922] for i in range(3)]).astype(int)
        log('secondary',d.name,k,centre.mean((1,2)))
        delta=centre[...,0]-centre[...,1]
        need(delta[1].min()>5 and abs(delta[[0,2]]).max()<=1,'secondary red visibility')
def normalization(e,d):
    # Normal view of a white dielectric with unit roughness. Independently
    # integrate its axially symmetric GGX response over polar cosine.
    d.mkdir()
    verts=[(x,y,4,0,0,-1,0,0) for y in (-.2,.2) for x in (-.2,.2)]
    (d/'vertices.bin').write_bytes(b''.join(struct.pack('<8f',*p) for p in verts))
    (d/'indices.bin').write_bytes(struct.pack('<6I',0,2,1,2,3,1))
    mat=dict(base=[1]*4,roughness=1,metallic=0,cutoff=-1,emissive=[0]*3)
    (d/'scene.json').write_text(json.dumps(dict(materials=[mat],draws=[dict(first=0,count=6,material=0,object=0)])))
    cases=[(0,1,1),(0,2,1),(0,2,4),(4,1,10),(4,2,10)]
    fs=[dict(eye=[0,0,0],forward=[0,0,1],right=[1,0,0],up=[0,.5625,0],tint=[1]*3,ambient=[0]*3,
             lights=[dict(position=[0,0,4-dist],radius=r,power=[I]*3)],offsets=[[0,0,0]]) for dist,r,I in cases]
    (d/'frames.json').write_text(json.dumps(fs))
    im=run.invoke(e,d,'ray64',len(fs),0,d/'control',range(len(fs)))
    x,w=np.polynomial.legendre.leggauss(96)
    for j,(dist,r,I) in enumerate(cases):
        c=0 if dist<r else math.sqrt(1-(r/dist)**2)
        mu=(x+1)*(1-c)/2+c
        F=.04+.96*(1-np.sqrt((1+mu)/2))**5
        L=I/(math.pi*r*r)*(1-c)*np.dot(w,mu*(1-F+F*.5/(mu+1)))
        expected=int(common.ref.display(np.asarray(L)))
        rgb=im[j][1079:1081,1919:1921].astype(int)
        log('normalization',cases[j],expected,rgb.min(),rgb.max())
        need(np.max(np.abs(rgb-expected))<=1,'sphere normalization')

def cycles(d,box=None):
    ref=common.ref
    src=ref.adapter()
    src=src.replace("l.location=source['position']","l.location=source['position'];l.data.shadow_soft_size=source['radius']")
    extra='c.max_bounces=0\n'
    if box:
        x,y=box
        extra+=f'r.use_border=True;r.use_crop_to_border=False;r.border_min_x={(x-2)/3840};r.border_max_x={(x+242)/3840};r.border_min_y={1-(y+242)/2160};r.border_max_y={1-(y-2)/2160}\n'
    src=src.replace('for i in a.indices:\n',extra+'for i in a.indices:\n')
    need('l.data.shadow_soft_size=source' in src and extra in src,'reference changed')
    p=d/'ref.py';p.write_text(src)
    cmd=[os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),'-b','--factory-startup','--python-exit-code','1','-P',p,'--',d/'sphere',d/'raw','--indices',*map(str,ids[:2] if box else ids),'--samples',str(256 if box else 12),'--seeds','2031','2032']
    with tempfile.TemporaryFile('w+t') as f:
        if subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT).returncode:
            f.seek(0);raise RuntimeError(f.read()[-3000:])
    out={}
    for i in (ids[:2] if box else ids):
        a,b=[np.load(d/f'raw/{i}-{j}.npy',mmap_mode='r') for j in (2031,2032)]
        if box:a,b=a[y:y+240,x:x+240],b[y:y+240,x:x+240]
        out[i]=np.stack([ref.display(z) for z in ((a+b)*.5,a,b)])
    shutil.rmtree(d/'raw')
    return out
def images(e,d,plate):
    godot(d,d/'godot',True)
    modes=('godot','point','ray4','ray16','proof16','ray64')
    def read(k,i):
        if k=='godot':return run.rgb(d/f'godot/{i:06d}.png')
        p=d/f'img{k}-{i}'
        if not p.exists():return run.invoke(e,packet(d,k),k,1,i,p,[i])[i]
        return run.rgb(p/f'{i:06d}.png')
    # Select a penumbra before looking at the physical reference.
    diff=(read('ray4',0).astype('f4')-read('ray64',0))**2
    cost=diff.reshape(9,240,16,240,3).mean((1,3,4))
    y,x=[int(i)*240 for i in np.unravel_index(cost[1:-1,1:-1].argmax(),(7,14))]
    x+=240;y+=240
    log('crop',x,y)
    full=cycles(d);crop=cycles(d,(x,y))
    old=cycles(d,(1200,720)) if (x,y)!=(1200,720) else crop
    for k in modes:
        log('interior crop',k,run.pair_rms(np.stack([read(k,j)[720:960,1200:1440].astype(float)-old[j][0] for j in (0,1)])))
    for k in ('ray16','proof16'):
        run.MODES[k+'owner']=run.MODES[k]+' --camera-owner'
        for i in ids:need(np.array_equal(read(k+'owner',i),read(k,i)),'owner mismatch')
    for i in (0,31):
        ref=np.stack([full[i],full[i+1]],axis=1)
        log('split proxy',i,run.pair_rms((ref[1].astype(float)-ref[2])*.5))
        for k in modes:
            pair=np.stack([read(k,j) for j in (i,i+1)])
            q,_=run.measure(pair,ref)
            log(i,k,q['rms'],q['worst'],q['rgb'])
            if k=='proof16':
                need(all(np.array_equal(read('ray16',j),pair[j-i]) for j in (i,i+1)),'proof mismatch')
    def detail(k):
        if k=='cycles':return np.stack([crop[j][0] for j in (0,1)])
        return np.stack([read(k,j)[y:y+240,x:x+240] for j in (0,1)])
    log('crop split proxy',run.pair_rms(np.stack([(crop[j][1].astype(float)-crop[j][2])*.5 for j in (0,1)])))
    for k in modes:log('crop',k,run.pair_rms(detail(k).astype(float)-detail('cycles')))
    if plate:
        im=Image.new('RGB',(1524,580),'#12171e');draw=ImageDraw.Draw(im)
        font=ImageFont.truetype('/System/Library/Fonts/Supplemental/Arial.ttf',18)
        draw.text((12,12),f'Truck Town    /    moving light and shadow, frames 0 and 1    /    native 4K crop ({x}, {y})    /    direct light',fill='white',font=font)
        for j,(k,name) in enumerate(zip((*modes[:4],'ray64','cycles'),('Godot Fast, point','World hard, point','Sphere, 4 rays','Sphere, 16 rays','Sphere, 64 rays','Cycles sphere, 512 paths'))):
            u=12+j*250;draw.text((u,45),name,font=font,fill='white')
            for n,a in enumerate(detail(k)):im.paste(Image.fromarray(a.astype('u1')),(u,76+n*250))
        im.save(plate,quality=96,subsampling=0)
def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('actions',nargs='+',choices=['timing','audit','images','normalization'])
    p.add_argument('--plate',type=Path)
    a=p.parse_args()
    prepare(d);run.build(d/'engine');e=d/'engine/world'
    log('source',comparison.fingerprint(run.files(e.parent)),run.inputs(d/'sphere'))
    for k in a.actions:
        if k=='normalization':normalization(e,d/'norm')
        elif k=='images':images(e,d,a.plate)
        else:globals()[k](e,d)
if __name__=='__main__':sys.exit(scratch.managed(main))
