"""Short native lighting comparisons. Retain aggregates, never frame directories."""
import argparse,csv,hashlib,json,os,re,subprocess,tempfile,time
from pathlib import Path
import numpy as np
from PIL import Image
here=Path(__file__).resolve().parent
assets=here.parents[1]/'benchmarks/aspect-world/assets'
modes={
 'map':'--bypass','plane':'--bypass --plane-shadow','hard':'--bypass --ray-direct',
 'repair':'--bypass --plane-shadow --ray-direct',
 'return':'','layers':'--layered','donors':'--layered --ray-donors',
 'allRay':'--ray-donors --ray-direct','hybrid':'--layered --ray-donors --plane-shadow --ray-direct',
 'compact':'--shadow-size 256 --layered --ray-donors --plane-shadow --ray-direct',
 'smallMap':'--shadow-size 256 --bypass --layered',
 'smallRepair':'--shadow-size 256 --bypass --layered --plane-shadow --ray-direct',
}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write():
    tmp=args.out.with_suffix('.tmp')
    tmp.write_text(json.dumps(report,indent=1,allow_nan=False)+'\n')
    tmp.replace(args.out)
def run(room,name,count,frames=None):
    with tempfile.TemporaryDirectory() as tmp:
        out=Path(tmp)/'out'
        cmd=[exe,'--legacy-packet','--scene',assets/room/'scene.json','--count',str(count),'--out',out,*modes[name].split()]
        if frames is not None:
            p=Path(tmp)/'frames.json';p.write_text(json.dumps(frames));cmd+=['--frames',p]
        if args.action!='rates':cmd+=['--capture']
        log=subprocess.check_output(cmd,text=True)
        assert 'native=3840x2160' in log
        rows=list(csv.DictReader((out/'frames.csv').open()))
        assert [int(r['frame']) for r in rows]==list(range(count))
        if args.action!='rates':
            images=np.stack([np.asarray(Image.open(out/f'{i:06d}.png').convert('RGB')) for i in range(count)])
            assert images.shape==(count,2160,3840,3)
            return images
        report['device']=next(x.split(' native=')[0] for x in log.splitlines() if x.startswith('device='))
        def col(k):return np.array([float(r[k]) for r in rows])
        # Prior completion to current completion includes logging and all host gaps.
        ms=np.diff(col('done_us'))[7:]/1000
        d=dict(initThroughFirstMs=col('done_us')[0]/1000,meanMs=ms.mean(),p95Ms=np.percentile(ms,95),
               maxMs=ms.max(),late=int((ms>25/6).sum()),gpuMs=col('gpu_ms')[8:].mean(),
               hostUpdateEncodeSubmitMs=(col('submitted_us')-col('begin_us'))[8:].mean()/1000,
               draws=col('draws')[8:].mean(),triangles=col('triangles')[8:].mean(),
               metalBytes=int(col('allocated_bytes').max()),rssBytes=int(re.search(r'maxrss_bytes=(\d+)',log)[1]),
               csvSha=sha(out/'frames.csv'))
        print(room,name,round(ms.mean(),3),d['late'],flush=True)
        return d

def rms(x):return float(np.sqrt(np.mean(np.square(x,dtype='f4'),dtype='f8')))
def compare(x,y):
    e=x.astype('i2')-y
    return dict(rgb=rms(e),motion=rms(e[1]-e[0]),peak=int(np.abs(e).max()),
                changed=[int(np.any(i,axis=2).sum()) for i in e])
def images(room):
    result=report[room]={}
    refs={}
    for name,ref in [('hard',None),('map','hard'),('plane','hard'),('repair','hard'),
                     ('smallMap','hard'),('smallRepair','hard'),('return',None),('layers','return'),
                     ('donors','return'),('allRay',None),('hybrid','allRay'),('compact','allRay')]:
        x=run(room,name,2)
        if ref is None:refs[name]=x
        result[name]=dict(rgbSha=hashlib.sha256(memoryview(x)).hexdigest())
        if ref:result[name].update(reference=ref,**compare(x,refs[ref]))
        if name=='map':refs['map']=x
        if name=='repair':sheet(room,refs['map'],x,refs['hard'])
        print(room,name,result[name].get('rgb'),flush=True);write()
def sheet(room,base,new,ray):
    # Pick the most changed 256 square by mean absolute display difference.
    d=np.abs(base[0,:2048].astype('i2')-new[0,:2048]).reshape(8,256,15,256,3).mean((1,3,4))
    y,x=(int(v)*256 for v in np.unravel_index(d.argmax(),d.shape))
    report[room]['cropXY']=[x,y]
    b,n,r=[v[:,y:y+256,x:x+256].astype('i2') for v in (base,new,ray)]
    amp=lambda e:np.clip(128+4*e,0,255)
    rows=[[b[0],n[0],r[0]],[amp((v-r)[0]) for v in (b,n,r)],
          [amp((v-r)[1]-(v-r)[0]) for v in (b,n,r)]]
    Image.fromarray(np.vstack([np.hstack(row) for row in rows]).astype('u1')).save(args.out.parent/(room+'.png'))
def variable():
    f=json.loads((assets/'first/frames.json').read_text())[0]
    a,b=[dict(position=f['light'+k],power=f['power'+k]) for k in ('','2')]
    dark=dict(position=a['position'],power=[0]*3)
    frames=[f,dict(f,lights=[a,b]),dict(f,lights=[a]),dict(f,lights=[a,b]+[dark]*30),dict(f,lights=[a,b])]
    for name in ('layers','hybrid'):
        x=run('first',name,len(frames),frames)
        report[name]=[dict(changed=int(np.any(i!=x[0],axis=2).sum()),peak=int(np.abs(i.astype('i2')-x[0]).max())) for i in x]
        write()
        assert report[name][2]['changed']>0
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['rates','images','variable'])
    p.add_argument('out',type=Path);p.add_argument('--engine',type=Path,default=here.parent/'engine')
    args=p.parse_args();exe=args.engine/'world'
    report=dict(source={x.name:sha(x) for x in sorted(args.engine.iterdir()) if x.suffix in ('.mm','.h','.metal') or x.name=='build.sh'},
                binary=sha(exe),modes=modes)
    if args.action=='variable':variable()
    elif args.action=='images':
        for room in ('first','second'):images(room)
    else:
        modes.update(
            fast='--layered --shadow-size 256',
            fastDonors='--layered --shadow-size 256 --ray-donors',
            player='--reflect --normals --glass',
            playerLayers='--reflect --normals --glass --layered',
            playerDonors='--reflect --normals --glass --layered --ray-donors',
            optics='--near --normals --glass',
            opticsRepair='--near --normals --glass --layered --ray-donors --plane-shadow --ray-direct')
        power=lambda:subprocess.check_output(['pmset','-g','batt'],text=True).strip()
        report.update(before=power(),first={},second={})
        for room in ('first','second'):
            for name in (modes if room=='first' else reversed(modes)):
                report[room][name]=run(room,name,40);write()
        report['after']=power();write()
