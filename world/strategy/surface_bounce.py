"""Native receiver return. Disposable dynamic clocks, moving occlusion and physical images."""
import argparse, json, os, shutil, struct, subprocess, sys, tempfile
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmark'))
import common, comparison, run, scratch
from run import np, need
from PIL import Image, ImageDraw, ImageFont

ids=(0,1,31,32)
scene=run.W/'assets/town_view'
flags='--hard-rays --ordered-landings'
modes=('grid','s4','s16','sky16')
run.MODES.update(grid=flags,**{'s'+str(n):flags+' --surface-bounce '+str(n) for n in (4,16,64,256)})
for n in (16,64,256):run.MODES['sky'+str(n)]=run.MODES['s'+str(n)]+' --donor-sky'
def log(*a):print(*a,flush=True)
def rms(x):return float(np.mean(x.astype(float)**2)**.5)

def fixture(exe,d,path):
    # Dark camera sees a diffuse plane. Behind camera is an emitter and a
    # moving, larger shutter. A closed shutter must not leak into the centre.
    d.mkdir()
    v=[];ix=[];draws=[]
    sheets={'primary':[(4,-5,5),(-2,-10,10),(-1,-13,13)],
            'mirror':[(-2,-5,5),(1,.3,8),(.5,.1,10),(4,-5,5)],
            'glass':[(4,-5,5),(3,.3,8),(3.5,.1,10),(2,-5,5)]}[path]
    for m,(z,left,right) in enumerate(sheets):
        j=len(v)
        v.extend((x,y,z,0,0,-1,0,0) for y in (-10,10) for x in (left,right))
        draws.append(dict(first=len(ix),count=6,material=m,object=m))
        ix.extend(j+i for i in (0,2,1,2,3,1))
    (d/'vertices.bin').write_bytes(b''.join(struct.pack('<8f',*p) for p in v))
    (d/'indices.bin').write_bytes(struct.pack(f'<{len(ix)}I',*ix))
    materials=[dict(base=[1,1,1,1],roughness=.7,metallic=0,cutoff=-1,emissive=[float(i==1),0,0]) for i in range(3)]
    if path!='primary':
        materials.append(dict(materials[0],metallic=int(path=='mirror'),transmission=int(path=='glass')))
    (d/'scene.json').write_text(json.dumps(dict(materials=materials,draws=draws)))
    frames=[dict(eye=[0,0,0],forward=[0,0,1],right=[1,0,0],up=[0,.5625,0],
                 lights=[dict(position=[0,0,1],power=[0]*3)],tint=[1]*3,ambient=[0]*3,
                 offsets=[[0,0,0],[0,0,0],[x,0,0]]+[[0,0,0]]*(len(sheets)-3)) for x in (0,30,0)]
    (d/'frames.json').write_text(json.dumps(frames))
    for k in (['grid','s4','s16'] if path=='primary' else ['s16']):
        q=run.invoke(exe,d,k,3,0,d/k,range(3))
        centre=np.stack([q[i][1078:1082,1918:1922] for i in range(3)])
        log('shutter',k,centre.mean((1,2)))
        if k!='grid':
            need(not centre[[0,2]].any() and centre[1,:,:,0].min()>0 and not centre[1,:,:,1:].any(),'shutter leaked or omitted source')

    if path=='primary':
        # At a grazing view, interpolated normal points away from the eye
        # but into the visible side. Flipping its hemisphere toward the
        # eye and then clipping it against the face loses all sky below.
        slope=np.array([.10,0,-1.]);slope/=np.linalg.norm(slope)
        verts=np.fromfile(d/'vertices.bin','<f4').reshape(-1,8)
        verts[:4,3:6]=slope
        verts[:4].tofile(d/'vertices.bin')
        (d/'indices.bin').write_bytes(struct.pack('<6I',*ix[:6]))
        mats=dict(materials=materials,draws=draws[:1])
        (d/'scene.json').write_text(json.dumps(mats))
        # Place the eye 12 units left of the centre, one unit in front.
        w=np.array([12.,0.,1.]);w/=np.linalg.norm(w)
        f=dict(frames[0],eye=[-12,0,3],forward=w.tolist(),right=[w[2],0.,-w[0]],ambient=[.2]*3,offsets=[[0,0,0]])
        (d/'frames.json').write_text(json.dumps([f]))
        store=run.invoke(exe,d,'s16',1,0,d/'graze',[0])[0]
        centre=store[1078:1082,1918:1922]
        log('grazing minimum',centre.min())
        need(centre.min()>100,'lost visible sky at grazing incidence')
def clock(exe,d):
    results={k:[] for k in modes}
    for j,order in enumerate((modes,modes[::-1])):
        for k in order:
            t=d/(k+str(j))
            q=run.invoke(exe,scene,k,64,0,t)
            rows=run.read(t/'frames.csv')
            dt=np.diff([float(rows[0]['begin_us'])]+[float(r['done_us']) for r in rows])/1000
            log(k,'mean ms, p95/p99, GPU, first, Metal, RSS',dt.mean(),np.percentile(dt,[95,99],method='higher'),q['gpu'],q['launch_first'],q['metal'],q['rss'],q['power'])
            results[k].append(dt)
    for k in modes:
        dt=np.concatenate(results[k])
        log('pooled',k,dt.mean(),1000/dt.mean(),np.percentile(dt,[95,99],method='higher'))
        log('split',k,run.power(),common.split(exe,scene,None,k,8,d/('split'+k)),run.power())

def cycles(d,patch,depth=6,sky=True,linear=False):
    ref=common.ref
    src=ref.adapter()
    indices=ids
    if patch:
        indices=[31]
        marker='for i in a.indices:\n'
        need(src.count(marker)==1,'review reference adapter')
        src=src.replace(marker,'''r.use_border=True
r.border_min_x,r.border_max_x=2678/3840,2962/3840
r.border_min_y,r.border_max_y=278/2160,562/2160
r.use_crop_to_border=False
'''+marker)
    if linear:
        src=src.replace('for i in a.indices:',f'c.max_bounces={depth}\nfor i in a.indices:')
        if not sky:
            mark="bg.inputs[1].default_value=1"
            need(src.count(mark)==1,'review sky toggle')
            src=src.replace(mark,'bg.inputs[1].default_value=0')
    p=d/'cycles.py';p.write_text(src)
    cmd=[os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),
         '-b','--factory-startup','--python-exit-code','1','-P',p,'--',scene,d/'raw',
         '--indices',*map(str,indices),'--samples',str(128 if patch else 16),'--seeds','2031','2032']
    with tempfile.TemporaryFile(mode='w+t') as f:
        if subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT).returncode:
            f.seek(0);raise RuntimeError(f.read()[-2500:])
    out={}
    for i in indices:
        a,b=[np.load(d/f'raw/{i}-{j}.npy',mmap_mode='r') for j in (2031,2032)]
        if patch:a,b=a[crop],b[crop]
        out[i]=np.stack([x.copy() if linear else ref.display(x) for x in ((a+b)*.5,a,b)])
    shutil.rmtree(d/'raw')
    return out

crop=np.s_[1600:1880,2680:2960]
road=np.s_[80:200,80:200]
def decomposition(d):
    x={(n,sky):cycles(d,True,n,sky,True)[31][:,80:200,80:200].astype(float) for n,sky in [(0,False),(0,True),(1,False),(1,True),(6,True)]}
    for key,z in [('direct black sky',x[0,False]),('direct environment',x[0,True]-x[0,False]),
                  ('one return black sky',x[1,False]-x[0,False]),
                  ('one return environment',x[1,True]-x[0,True]-x[1,False]+x[0,False]),
                  ('later paths',x[6,True]-x[1,True])]:
        y=z.mean((1,2))
        log('linear road',key,y[0],'half split',.5*abs(y[1]-y[2]))
def images(exe,d,plate):
    import town
    refs=cycles(d,False)
    near=cycles(d,True)[31]
    town.godot(d/'godot','fast',True)
    rows={};grazing={}
    for k in ('godot',*modes,'s64','sky64','sky256'):
        selected=[0,31] if k=='sky256' else ids
        if k=='godot':ims={i:run.rgb(d/f'godot/{i:06d}.png') for i in selected}
        else:ims={i:run.invoke(exe,scene,k,1,i,d/(k+'-'+str(i)),[i])[i] for i in selected}
        detail=rows[k]=ims[31][crop].copy()
        e=detail[road].astype(float)-near[0][road]
        log('road',k,'RMS, mean signed RGB',rms(e),e.mean((0,1)))
        grazing[k]=ims[0][280:560,3560:3840].copy()
        log('grazing tile',k,rms(ims[0][360:480,3720:].astype(float)-refs[0][0,360:480,3720:]))
        if k=='sky256':continue
        for i in (0,31):
            pair=np.stack([ims[i],ims[i+1]])
            ref=np.stack([refs[i],refs[i+1]],axis=1)
            score,_=run.measure(pair,ref)
            log(k,i,'RMS space/change, bias, worst tiles, hashes',score['rms'],score['bias'],score['worst'],score['rgb'])
            if k=='godot':log('reference split half',run.pair_rms((ref[1].astype(float)-ref[2])*.5))
    log('road split half',rms((near[1][road].astype(float)-near[2][road])*.5))
    if plate:
        keys=['godot','grid','s16','sky16','sky256']
        labels=['Godot Fast','Previous hard','16 directions','16 + donor sky','256 + donor sky','Cycles']
        plateImage=Image.new('RGB',(6*292+12,2*370+12),'#11171d')
        draw=ImageDraw.Draw(plateImage)
        font=ImageFont.truetype('/System/Library/Fonts/Supplemental/Arial.ttf',19)
        for row,(title,imgs,ref) in enumerate([
            ('Truck Town     /     road, pose 31     /     native 4K, 1:1 crop     /     Cycles 256 paths per pixel',rows,near[0]),
            ('Grazing grass, pose 0     /     native 4K, 1:1 crop     /     Cycles 32 paths per pixel',grazing,refs[0][0,280:560,3560:3840])]):
            y=12+row*370
            draw.text((12,y),title,font=font,fill='white')
            for j,(a,label) in enumerate(zip([imgs[k] for k in keys]+[ref],labels)):
                x=12+j*292
                draw.text((x,y+32),label,font=font,fill='white')
                plateImage.paste(Image.fromarray(a.astype('u1')),(x,y+60))
        plateImage.save(plate,quality=95,subsampling=0)

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('actions',nargs='+',choices=['fixture','clock','images','decomposition'])
    p.add_argument('--plate',type=Path)
    a=p.parse_args()
    run.build(d/'engine')
    exe=d/'engine/world'
    log('source',comparison.fingerprint(run.files(exe.parent)),'packet',comparison.fingerprint(run.inputs(scene)),flags)
    if 'fixture' in a.actions:
        for path in ('primary','mirror','glass'):fixture(exe,d/path,path)
    if 'clock' in a.actions:clock(exe,d)
    if 'images' in a.actions:images(exe,d,a.plate)
    if 'decomposition' in a.actions:decomposition(d)

if __name__=='__main__':sys.exit(scratch.managed(main))
