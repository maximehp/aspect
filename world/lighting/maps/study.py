"""One integrated renderer, matched map sizes and dynamic inputs. Keep summaries only."""
import argparse,csv,hashlib,json,math,os,subprocess,sys,tempfile,time
from pathlib import Path
import numpy as np
from PIL import Image
sys.dont_write_bytecode=True
here=Path(__file__).resolve().parent
world=here.parents[1]
sys.path.insert(0,str(world/'benchmark'))
import reference as ref
assets=ref.W/'assets'
common='--reflect --rough 4 --normals --glass'
modes={'reflective':'--layered','raster':'--layered --ray-donors','trace':'--ray-maps',
       'opaque':'--ray-direct --ray-donors','alpha':'--ray-direct --ray-donors --alpha-rays',
       'repair':'--ray-maps --plane-shadow --ray-direct'}
cells=[(size,m) for size in (256,128) for m in ('raster','trace')]+[(256,'reflective')]
def write():
    t=a.output.with_suffix('.tmp')
    t.write_text(json.dumps(report,indent=1,allow_nan=False)+'\n');t.replace(a.output)
def source(root):
    return {p.name:ref.sha(p) for p in sorted(root.iterdir()) if p.suffix in ('.h','.metal','.mm') or p.name in ('world','build.sh')}
def eight(poses):
    # Split each moving source into four with distinct smooth trajectories.
    # Keep total RGB power fixed. These extra indoor lights are cost probes.
    result=[]
    for i,f in enumerate(poses):
        lights=[]
        for k in ('','2'):
            for j in range(4):
                t=i*(.067+.011*j)+j*math.pi/2
                pos=np.array(f['light'+k])+[.18*math.cos(t),.08*math.sin(1.3*t),.18*math.sin(t)]
                lights.append(dict(position=pos.tolist(),power=(np.array(f['power'+k])/4).tolist()))
        result.append(dict(f,lights=lights))
    return result
def rms(x):return float(np.sqrt(np.mean(np.square(x,dtype='f4'),dtype='f8')))
def scores(x,y):
    e=x.astype('i2')-y
    return dict(rgb=rms(e),change=rms(e[1]-e[0]),peak=int(np.abs(e).max()),
                changed=[int(np.any(i,axis=2).sum()) for i in e])
def depth(x,y):
    assert x.shape==y.shape and np.isfinite(x).all() and np.isfinite(y).all()
    valid=(x>0)&(y>0)
    rel=np.abs(x[valid]-y[valid])/y[valid]
    return dict(texels=x.size,unequal=int((x!=y).sum()),onlyTrace=int(((x>0)&(y==0)).sum()),
        onlyRaster=int(((x==0)&(y>0)).sum()),both=int(valid.sum()),relativeAbove1e4th=int((rel>1e-4).sum()),
        maxRelative=float(rel.max(initial=0)),maxDepth=float(np.abs(x-y).max()))
def invoke(scene,frames,flags,n,first=0,capture=False,audit=False,exe=None):
    with tempfile.TemporaryDirectory() as d:
        root=Path(d);out=root/'out'
        cmd=[exe or a.engine/'world','--legacy-packet','--scene',scene/'scene.json','--out',out,'--count',str(n),'--start',str(first),*flags.split()]
        if frames:
            p=root/'frames.json';p.write_text(json.dumps(frames));cmd+=['--frames',p]
        if capture:cmd+=['--capture']
        if audit:cmd+=['--save-depth']
        log=subprocess.check_output(cmd,text=True)
        assert 'native=3840x2160' in log
        rows=list(csv.DictReader((out/'frames.csv').open()))
        assert [int(r['frame']) for r in rows]==list(range(first,first+n))
        if capture:
            rgb=np.stack([np.asarray(Image.open(out/f'{i:06d}.png').convert('RGB')) for i in range(first,first+n)])
            assert rgb.shape==(n,2160,3840,3)
            z=np.stack([np.fromfile(out/f'{i:06d}.depth','<f4') for i in range(first,first+n)]) if audit else None
            return rgb,z
        def col(k):return np.array([float(r[k]) for r in rows])
        t=np.diff(np.r_[col('begin_us')[0],col('done_us')])/1000
        assert (t>0).all() and (col('gpu_ms')>0).all()
        w=t[4:]
        report['device']=next(l.split(' native=')[0] for l in log.splitlines() if l.startswith('device='))
        return dict(firstDoneMs=col('done_us')[0]/1000,firstFrameMs=t[0],allMean=t.mean(),allLate=int((t>25/6).sum()),
            mean=w.mean(),p95=np.percentile(w,95),worst=w.max(),late=int((w>25/6).sum()),
            gpu=col('gpu_ms')[4:].mean(),host=(col('submitted_us')-col('begin_us'))[4:].mean()/1000,
            allocated=int(col('allocated_bytes').max()),draws=col('draws')[4:].mean(),triangles=col('triangles')[4:].mean(),
            csv=ref.sha(out/'frames.csv'))
def references(room,scene,first):
    with tempfile.TemporaryDirectory() as tmp:
        cache=Path(tmp)/'reference.npy'
        ref.prepare(scene,first,cache,spp=4 if room=='wood' else 16)
        x,m=ref.checked(cache,ref.inputs(scene),first)
        x=x.copy()
        events=m['events']
    return x,dict(digest=ref.digest(x),drawGap=scores(x[1],x[2]),draws=[{k:e[k] for k in ('frame','seed','spp','raw')} for e in events if 'raw' in e and e.get('frame') in (first,first+1)])
def crop(name,r,t,reference):
    # Select largest temporal disagreement. Compare the same physical reference.
    e=t.astype('i2')-r
    diff=e[1]-e[0]
    tiles=np.square(diff,dtype='f4').reshape(9,240,16,240,3).mean((1,3,4))
    y,x=[int(i)*240 for i in np.unravel_index(tiles.argmax(),tiles.shape)]
    def patch(v):return v[:,y:y+240,x:x+240].astype('i2')
    base=patch(reference)
    def panel(v):
        q=patch(v);d=q-base
        return np.vstack([q[0],np.clip(128+4*d[0],0,255),np.clip(128+4*(d[1]-d[0]),0,255)])
    Image.fromarray(np.hstack([panel(v) for v in (r,t,reference)]).astype('u1')).save(a.output.parent/(name+'.png'))
    return [x,y]
def trial(room,count,first):
    scene=(a.wood/('base' if count==2 else 'eight')) if room=='wood' else assets/room
    frames=eight(ref.load(scene/'frames.json')) if room!='wood' and count==8 else None
    name=f'{room}-{count}-{first}'
    if name in report and report[name].get('done'):return
    row=report[name]=dict(inputs=ref.inputs(scene),rows={})
    if frames:row['generatedFrames']=hashlib.sha256(json.dumps(frames).encode()).hexdigest()
    refs=None
    if a.action=='images' and count==2:refs,row['reference']=references(room,scene,first)
    routes=cells.copy()
    if count==2:routes += [(256,'opaque'),(256,'alpha'),(128,'repair')]
    if first:routes=[(256,'raster'),(256,'trace')]
    if a.action=='rates' and count==8:routes.reverse()
    saved={};depths={}
    for size,mode in routes:
        label=f'{mode}{size}';flags=f'{common} --shadow-size {size} {modes[mode]}'
        if a.action=='rates':
            result=invoke(scene,frames,flags,16)
        else:
            audit=mode in ('raster','trace')
            x,z=invoke(scene,frames,flags,2,first,True,audit)
            result=dict(rgbSha=[ref.digest(v) for v in x])
            if refs is not None:result['physical']=[scores(x,y) for y in refs]
            if mode=='raster':
                saved[size]=x;depths[size]=z
            if mode=='trace':
                result['raster']=scores(x,saved[size])
                assert z.shape==(2,6*count*size*size)
                result['depth']=[depth(v,w) for v,w in zip(z,depths.pop(size))]
                if refs is not None and size==256 and first==0:result['xy']=crop(name,saved[size],x,refs[0])
                if size==256:saved['trace']=x
            if mode=='alpha':
                result['opaque']=scores(x,saved['opaque'])
                result['raster']=scores(saved[256],x);result['trace']=scores(saved['trace'],x)
            if mode=='opaque':saved[mode]=x
        row['rows'][label]=result;write()
        print(name,label,result.get('mean',result.get('raster','ok')),flush=True)
    row['done']=True;write()
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['rates','images'])
    p.add_argument('output',type=Path)
    p.add_argument('--engine',type=Path,default=world/'engine')
    p.add_argument('--wood',type=Path,required=True,help='contains base and eight packets')
    p.add_argument('--only',nargs='+')
    a=p.parse_args()
    report=ref.load(a.output) if a.output.exists() else dict(engine=source(a.engine),common=common,modes=modes)
    assert report['engine']==source(a.engine)
    power=lambda:subprocess.check_output(['pmset','-g','batt'],text=True).strip()
    if a.action=='rates':report['before']=power()
    cases=[(room,n,0) for n in (2,8) for room in ('wood','first','second')]
    if a.action=='images':cases+=[(room,2,31) for room in ('first','second')]
    for room,n,i in cases:
        if not a.only or f'{room}-{n}-{i}' in a.only:trial(room,n,i)
    if a.action=='rates':report['after']=power()
    assert report['engine']==source(a.engine)
    write()
