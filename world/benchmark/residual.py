"""Replay bounded visibility. All inputs, captures, builds and receipts are disposable."""
import argparse, json, math, os, re, subprocess, sys
from pathlib import Path
sys.dont_write_bytecode=True
import beams as b
from beams import run,np,need,ref,scratch

REV='e124e8d8d7330a5372bc2b4d00d39a4a9d7997ea'
URL=f'https://raw.githubusercontent.com/KhronosGroup/glTF-Sample-Assets/{REV}/Models/Sponza/glTF/'
def fetch(root):
    def get(name):
        need(Path(name).name==name,'unexpected dependency')
        subprocess.run(['curl','-fLsS','--retry','2','-o',root/name,URL+name],check=True)
    get('Sponza.gltf')
    s=root/'Sponza.gltf'
    need(run.sha(s)=='646c10cbc8fab990ca29f363e90e2d65155f3a3569506852eb1434a9465b9501','source')
    src=json.loads(s.read_text())
    for obj in src['buffers']+src['images']:get(obj['uri'])
    return s

def packet(src,d):
    subprocess.run([sys.executable,'-B',ref.WORLD/'import_gltf.py',src,d,'--eye','3.9','1.2','.42',
                    '--target','3.9','1.15','1.55','--scale','1'],check=True)
    def update(name,x):(d/name).write_text(json.dumps(x,allow_nan=False))
    s=json.loads((d/'scene.json').read_text())
    for draw in s['draws']:
        draw['object']=int(s['materials'][draw['material']]['cutoff']>=0)
    update('scene.json',s)
    poses=json.loads((d/'frames.json').read_text())[:64]
    for i,p in enumerate(poses):
        a=i*.13
        p['offsets'][1]=[.024*math.sin(a),.004*math.cos(2*a),.01*math.sin(3*a)]
        p['lights']=[dict(position=[x+.24*math.sin(a+j),y+.14*math.cos(a+j),z],
                          power=[k*(1+.25*math.cos(a+j)),k,k*.9])
                     for j,(x,y,z,k) in enumerate([(3.2,1.6,.4,9),(4.8,2.3,.8,12),(3.9,1.6,2.1,4),(-2,3,0,75)])]
        if 32<=i<48:
            p['eye']=[7.5,1.5+.1*math.sin(a),.35*math.cos(a)]
            p['forward']=[-1,0,0];p['right']=[0,0,-.7];p['up']=[0,.39375,0]
    update('frames.json',poses)
    (d/'SHA256SUMS').unlink()
    print('Sponza',run.sha(d/'scene.json'),run.sha(d/'frames.json'),flush=True)

def depth(d):
    # Count masked carriers along camera directions, before alpha and wall occlusion.
    s=json.loads((d/'scene.json').read_text())
    v=np.fromfile(d/'vertices.bin','<f4').reshape(-1,8)[:,:3]
    ix=np.fromfile(d/'indices.bin','<u4')
    tri=v[np.concatenate([ix[r['first']:r['first']+r['count']] for r in s['draws'] if r['object']]).reshape(-1,3)]
    for pose in (0,32):
        p=json.loads((d/'frames.json').read_text())[pose]
        t=tri+p['offsets'][1]-np.array(p['eye'])
        # Project positive-depth triangles onto a diagnostic 320 x 180 grid.
        f=np.array(p['forward']);r=np.array(p['right']);u=np.array(p['up'])
        z=t@f;t=t[np.all(z>.02,axis=1)];z=t@f
        uv=np.stack([t@r/z/(r@r),t@u/z/(u@u)],axis=-1)
        xy=(uv+1)*[160,90]-.5
        count=np.zeros((180,320),int)
        for q in xy:
            x,y=np.maximum(0,np.ceil(q.min(0)).astype(int))
            h,k=np.minimum([319,179],np.floor(q.max(0)).astype(int))
            if h<x or k<y:continue
            j,i=np.ogrid[y:k+1,x:h+1]
            a=np.stack([(i-X)*(Y1-Y)-(j-Y)*(X1-X) for (X,Y),(X1,Y1) in zip(q,np.roll(q,-1,axis=0))])
            count[y:k+1,x:h+1]+=np.all(a>=0,0)|np.all(a<0,0)
        print('masked',len(tri),pose,(count>0).mean(),count.mean(),np.percentile(count,[50,95,99,100]))

routes=dict(ray=b.modes['0'],span=b.modes['32'],prefix=b.modes['32']+' --beam-residual',
            witness=b.modes['32']+' --beam-witness',partial=b.modes['32']+' --beam-witness --beam-residual')
run.MODES.update(routes)
run.MODES.update(o1=b.base,single=routes['ray']+' --beam-single')
def power():return run.power().splitlines()[0]
def detail(d,t):
    # Preserve the full camera, native pixel filter, and full-size EXR coordinates.
    # A small extra margin keeps integer border rounding outside the reported crop.
    src=ref.adapter(True)
    marker='c.samples=a.samples'
    need(src.count(marker)==1,'Cycles adapter changed')
    py=t/'detail.py'
    py.write_text(src.replace(marker,'''r.use_border=True
r.use_crop_to_border=False
r.border_min_x=1716/3840
r.border_max_x=2124/3840
r.border_min_y=916/2160
r.border_max_y=1244/2160
'''+marker))
    outputs=t/'detail'
    subprocess.run([os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),
                    '-b','--factory-startup','--python-exit-code','1','-P',py,'--',d.resolve(),outputs,
                    '--indices','0','32','--samples','128','--seeds','4091','4092'],check=True)
    result={}
    for i in (0,32):
        a,b=[np.load(outputs/f'{i}-{s}.npy',mmap_mode='r')[920:1240,1720:2120].copy() for s in (4091,4092)]
        result[i]=ref.display((a+b)*.5)
        print('detail noise',i,run.rms((ref.display(a).astype('i2')-ref.display(b))*.5))
    return result
def physical(exe,d,t,plate):
    ids=[0,1,31,32]
    g=t/'godot'
    subprocess.run([sys.executable,'-B',ref.W/'third-party/run.py',d,'fast','capture',g,
                    '--poses',','.join(map(str,range(33))),'--save','0,1,31,32'],check=True)
    shots={'godot':{i:g/f'{i:06d}.png' for i in ids}}
    run.MODES.update(flatRay=routes['ray']+' --no-reflect',flatO1=b.base+' --no-reflect')
    for k in ('o1','ray','flatO1','flatRay'):
        shots[k]=run.invoke(exe,d,k,33,0,t/k,ids,paths_only=True)
    if plate:
        from PIL import Image,ImageDraw,ImageFont
        fine=detail(d,t)
        canvas=Image.new('RGB',(1640,1280),(18,20,24))
        label=ImageDraw.Draw(canvas)
        font=ImageFont.truetype('/System/Library/Fonts/Helvetica.ttc',19)
    for i in (0,31):
        cache=t/f'pair{i}.npy'
        ref.prepare(d,i,cache,spp=4,packet_basis=True)
        a,x,y=np.load(cache,mmap_mode='r').astype('i2')
        for k,paths in shots.items():
            delta=np.stack([run.rgb(paths[j]) for j in (i,i+1)])-a
            print('Cycles',i,k,run.pair_rms(delta),'worst tile',
                  [run.worst(run.tile(z)) for z in (delta[0],delta[1],delta[1]-delta[0])],flush=True)
        print('split',i,run.pair_rms((x-y)*.5),flush=True)
        for k,flat in [('o1','flatO1'),('ray','flatRay')]:
            diff=np.stack([run.rgb(shots[flat][j]).astype('i2')-run.rgb(shots[k][j]) for j in (i,i+1)])
            errors=np.concatenate((diff,(diff[1]-diff[0])[None]))
            tile=np.abs(errors).reshape(3,270,8,480,8,3).max(axis=(2,4,5))
            print('omission',i,k,'RGB RMS',run.pair_rms(diff),'max',tile.max(axis=(1,2)),
                  'per-state and joint fractions',[(v,(tile<=v).mean(axis=(1,2)),(tile.max(axis=0)<=v).mean()) for v in (1,4)])
            j,y0,x0=np.unravel_index(tile[:2].argmax(),tile[:2].shape)
            area=np.s_[8*y0:8*y0+8,8*x0:8*x0+8]
            print('largest omitted change',i+j,k,8*x0,8*y0,'against Cycles on that tile',
                  [run.rms(run.rgb(shots[m][i+j])[area]-a[j][area]) for m in (k,flat)],
                  'split',run.rms((x[j][area]-y[j][area])*.5))
            if plate:
                j=0 if i==0 else 1
                print('detail RMS',i+j,flat,run.rms(run.rgb(shots[flat][i+j])[920:1240,1720:2120].astype('i2')-fine[i+j]))
        if plate:
            j=0 if i==0 else 1
            top=j*640
            label.text((12,top+8),f'Sponza   /   native 3840 × 2160   /   pose {i+j}   /   overview and 1:1 centre detail',
                       font=font,fill='white')
            for col,name in enumerate(('Godot Fast','World O1 maps','World hard rays','Cycles, 8 paths above and 256 below')):
                rgb=a[j] if col==3 else run.rgb(shots[('godot','o1','ray')[col]][i+j])
                im=Image.fromarray(rgb.astype('uint8'))
                left=8+408*col
                label.text((left,top+42),name,font=font,fill='white')
                canvas.paste(im.resize((400,225),Image.Resampling.LANCZOS),(left,top+70))
                crop=rgb[920:1240,1720:2120]
                if col==3:crop=fine[i+j]
                else:print('detail RMS',i+j,name,run.rms(crop.astype('i2')-fine[i+j]))
                canvas.paste(Image.fromarray(crop),(left,top+303))
    if plate:
        with plate.open('xb') as f:canvas.save(f,'JPEG',quality=93,subsampling=0)
def diag(exe,d,root,k,n,flag):
    before=power()
    out=subprocess.check_output([exe,'--legacy-packet','--scene',d/'scene.json','--out',root,*run.MODES[k].split(),
                                 '--count',str(n),flag],text=True)
    if flag=='--beam-audit':
        x={int(i):int(v) for i,v in re.findall(r'\bb(\d+)=(\d+)',out)}
        print('audit',d.name,k,list(x.values()),flush=True)
        need(not any(x[j] for j in (3,4,5,9,10,11,18)),'failed visibility audit')
    else:
        a=re.findall(r'batch=(\d) hash=(\d+) ms=([\d.]+)',out)
        need(len(a)==2*n and all(a[j][1]==a[j+1][1] for j in range(0,len(a),2)),'permutation')
        print('batch',d.name,k,np.array([float(t) for _,_,t in a]).reshape(-1,2)[1:].mean(0),before,power(),flush=True)
        return [h for _,h,_ in a]
def service(exe,d,root,n):
    # Time the existing split preparation and actual binary batch on the same
    # traversal. Their sum estimates one fresh batch, excluding consumer setup.
    for rep in range(4):
        for k in (['ray','witness','partial'] if rep%2==0 else ['partial','witness','ray']):
            o=root/f'batch{rep}{k}'
            before=power()
            text=subprocess.check_output([exe,'--legacy-packet','--scene',d/'scene.json','--out',o,*routes[k].split(),
                                          '--count',str(n),'--beam-batch','--stages'],text=True)
            after=power()
            a=re.findall(r'batch=(\d) hash=(\d+) ms=([\d.]+)',text)
            need(len(a)==2*n and all(a[j][1]==a[j+1][1] for j in range(0,len(a),2)),'permutation')
            h=[x[1] for x in a]
            if rep==0 and k=='ray':control=h
            need(h==control,'service output')
            prep=np.mean([float(r['map_gpu_ms']) for r in run.read(o/'frames.csv')[1:]])
            evaluate=np.array([float(x[2]) for x in a]).reshape(-1,2)[1:].mean(0)
            print('service',d.name,k,prep,evaluate,prep+evaluate,before,after,flush=True)
def test(exe,d,root,actions,n,plate,sample):
    configs=list(routes)+(['single'] if d.name=='sponza' else [])
    if 'external' in actions:
        for _ in range(2):
            subprocess.run([sys.executable,'-B',ref.W/'third-party/run.py',d,'fast','rate',
                            '--poses',','.join(map(str,range(n)))],check=True)
    if 'time' in actions:
        clocks={k:[] for k in configs+['o1']}
        supplies={k:set() for k in clocks}
        for rep in range(2):
            for k in list(clocks)[::1 if rep==0 else -1]:
                q=run.invoke(exe,d,k,n,0,root/f't{rep}{k}')
                supplies[k].update(x.splitlines()[0] for x in q['power'])
                print('clock',d.name,k,q['power'][0].splitlines()[0],q['power'][1].splitlines()[0],
                      [q[x] for x in ['mean','fps','gpu','metal','rss']],flush=True)
                rows=run.read(root/f't{rep}{k}'/'frames.csv')
                clocks[k].append(np.diff([float(rows[0]['begin_us'])]+[float(r['done_us']) for r in rows])/1000)
                if d.name=='sponza' and n==64:
                    g=[float(r['gpu_ms']) for r in rows]
                    print('near wide near GPU',k,[np.mean(g[j:m]) for j,m in [(1,32),(32,48),(48,64)]])
        for k in clocks:
            run.MODES['stages']=run.MODES[k]+' --stages'
            o=root/f's{k}'
            q=run.invoke(exe,d,'stages',n,0,o)
            g,p,r=np.array([[float(row[key]) for key in ('gpu_ms','map_gpu_ms','return_gpu_ms')]
                            for row in run.read(o/'frames.csv')[1:]]).mean(0)
            whole=(np.mean(clocks[k]),np.percentile(clocks[k],[95,99],method='higher')) if len(supplies[k])==1 else 'mixed power, compare individual stable runs'
            print('mean',d.name,k,whole,
                  'prep return camera',p,r,g-p-r,[x.splitlines()[0] for x in q['power']],flush=True)
    if sample:
        need(d.name=='sponza' and not set(actions)&{'time','external','physical'},
             'sample is only for Sponza audit, images and batch')
        frames=d/'frames.json'
        poses=json.loads(frames.read_text())
        frames.write_text(json.dumps([poses[j] for j in [0,1,31,32,33,47,48,63]]))
        n=8
    if 'service' in actions:service(exe,d,root,n)
    if 'attribute' in actions:
        # Diagnostics change the optical model or nearest-owner policy.
        for _ in range(2):
            subprocess.run([sys.executable,'-B',ref.W/'third-party/run.py',d,'fast','rate',
                            '--poses',','.join(map(str,range(n)))],check=True)
        run.MODES.update(ordinary=b.base+' --beam-side 0',
                         flatRay=routes['ray']+' --no-reflect',
                         flatMap=b.modes['map']+' --no-reflect',orderedMap=b.modes['map'])
        keys=['ray','ordinary','flatRay','flatMap','orderedMap','o1']
        for rep in range(2):
            for k in keys[::1 if rep==0 else -1]:
                o=root/f'd{rep}{k}'
                q=run.invoke(exe,d,k,n,0,o)
                g=[float(row['gpu_ms']) for row in run.read(o/'frames.csv')[1:]]
                print('diagnostic',k,q['mean'],np.mean(g),[x.splitlines()[0] for x in q['power']],flush=True)
    for k in configs:
        if 'audit' in actions and k in routes and k!='ray':diag(exe,d,root/f'a{k}',k,n,'--beam-audit')
        if 'batch' in actions:
            h=diag(exe,d,root/f'b{k}',k,n,'--beam-batch')
            if k=='ray':baseline=h
            need(h==baseline,'batch vs hardware')
        if 'images' in actions:
            ids=list(range(n)) if sample else [0,1,31,32]
            files=run.invoke(exe,d,k,max(ids)+1,0,root/f'i{k}',ids,paths_only=True)
            h=[ref.digest(run.rgb(files[j])) for j in ids]
            if k=='ray':control=h
            print('image',d.name,k,h==control,flush=True)
            need(h==control,'PNG replay')
    if 'physical' in actions and d.name=='sponza':physical(exe,d,root/'physical',plate)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rooms',nargs='+',choices=['town_view','first','second','sponza'],default=['town_view','second','sponza'])
    p.add_argument('--actions',nargs='+',choices=['time','audit','images','batch','external','fixture','physical','attribute','service'],
                   default=['fixture','time','audit','images','batch','external','physical'])
    p.add_argument('--count',type=int,default=64,choices=range(2,65))
    p.add_argument('--build',type=Path)
    p.add_argument('--plate',type=Path,help='export one optional Sponza comparison JPEG')
    p.add_argument('--sample',action='store_true',help='eight selected Sponza diagnostic poses')
    p.add_argument('--source',type=Path,help='local verified Khronos Sponza.gltf')
    a=p.parse_args()
    def work(root):
        build=a.build or root/'build'
        if not a.build:run.build(build)
        exe=build/'world'
        print('engine',b.c.comparison.fingerprint(run.files(build)),flush=True)
        if 'fixture' in a.actions:
            f=root/'fixture';f.mkdir()
            b.modes.update(routes)
            b.fixture(exe,f,['partial','prefix'])
        for name in a.rooms:
            d=(ref.W/'assets'/name).resolve()
            if name=='sponza':
                d=root/name;packet(a.source or fetch(root),d);depth(d)
            test(exe,d,root/(name+'-test'),a.actions,a.count,a.plate,a.sample)
    return scratch.managed(work)
if __name__=='__main__':sys.exit(main())
