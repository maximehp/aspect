"""Standalone Metal adoption trial. Keep aggregate costs, never raw scratch."""
import sys
sys.dont_write_bytecode=True
import argparse,copy,hashlib,os,re,subprocess,time,shutil
from pathlib import Path
from PIL import Image,ImageDraw
import external_ray as x
from collective import run,comparison,need,np,log,scratch,M,f
from collective_external import score
from external_current import inputs
here=Path(__file__).resolve().parent
modes=dict(H=0,N=1,F=2,P=3,L=4,R=7,A=8,C=9,B=9,D=10,O=11,U=0,V=1,W=8,K=12,X=12,J=-1,Y=-1,I=-2,Z=-2)
stats={0:'fallback',1:'baseOpen',2:'baseDark',3:'extraDark',4:'mixedOldDark',5:'extraOpen',6:'oldOpen',
       7:'falseOpen',8:'falseDark',9:'lit',10:'thin',11:'thinLit',12:'thinAnswered',13:'newLit',14:'newBlock',
       32:'seedUnknown',33:'seedOpen',35:'seedFace',36:'visits',37:'conditional',40:'surface',41:'entrant',43:'reuseOpen',
       45:'reuseBlock',46:'rejected',47:'enteredBlock',49:'lookupRays',50:'contacts',51:'wholeDark',52:'edgeAdds',53:'lostBase'}
gates=np.array([[15,20,65,85,22,28,255],[9,12,48,60,12,15,192],
                [7,10,40,50,8,10,128],[6.8,10,40,50,6,8,96]])
def compiler(e):
    src=(e/'domain.metal').read_text()
    # Import just the visibility producer and point query from the same source
    # as World. No directional response, sampling or material implementation.
    start=src.index('#if SOURCE_METHOD>=23\n#if (SOURCE_METHOD>=30')
    optics=src[:src.index('inline uint domainFind(')]+src[start:src.index('// collective begin',start)]
    tile=(e/'domain_tile.metal').read_text().replace('#include "contour.metal"',(e/'contour.metal').read_text())
    clear=(here/'clearance.metal').read_text()
    branch='else{c.info.xyz=uint3(3,ptr,group);return c;}'
    need(clear.count(branch)==1,'conditional visibility source drift')
    clear=clear.replace(branch,'\n#if MODE>=8\nelse if(!c.info.y){c.info.y=ptr;c.info.z=group;}\n#endif\n'+branch)
    clear='#if MODE>=8\n#define CLEAR_REFINE 1\n#endif\n'+clear
    return '#define SOURCE_METHOD 36\n'+optics.replace('#include "domain_tile.metal"',tile)+'\n'+clear
def build(d,e,existing=None):
    body=(here/'native_host.metal').read_text().replace('// FRAME',(here/'native_host.h').read_text()).replace('// ASPECT VISIBILITY',compiler(e))
    hashes={p.name:run.sha(p) for p in [here/'native_host.mm',e/'domain.h',e/'occupied.h',e/'contour.h',here/'native_host.py']}
    hashes['shader']=hashlib.sha256(body.encode()).hexdigest()
    header=(e/'domain.h').read_text()
    need(header.count('memcpy(dst,')==1 and header.count('memcpy(dst+')==1,'copy hook')
    (d/'domain.h').write_text(header.replace('memcpy(dst','hostCopy(dst'))
    if existing:shutil.copy2(existing,d/'app')
    else:subprocess.run(['xcrun','clang++','-std=c++17','-O3','-fobjc-arc','-Wall','-I'+str(d),'-I'+str(e),here/'native_host.mm',
                         '-framework','Cocoa','-framework','Metal','-framework','MetalKit','-o',d/'app'],check=True)
    (d/'source').write_text(body)
    cpp=(here/'visibility_consumer.cpp').read_text().split('enum Decision')[0]
    cpp=x.replace(cpp,'Triangle {F a,b,c;','Triangle {V a,b,c;')
    cpp=x.replace(cpp,'sizeof(Triangle)==36','sizeof(Triangle)==72')+(here/'native_truth.cpp').read_text()
    hashes['truth']=hashlib.sha256(cpp.encode()).hexdigest()
    (d/'truth.cpp').write_text(cpp)
    return comparison.fingerprint(hashes)
def packet(d,scene,imported):
    x.packet(d,scene,False,imported)
    p=d/'sphere';digest=comparison.fingerprint(run.inputs(p))
    need(digest.startswith(inputs[scene]),'source drift')
    states=run.load(p/'frames.json');s=run.load(p/'scene.json')
    moves={j:0 for j,(a,b) in enumerate(zip(states[0]['offsets'],states[1]['offsets'])) if a!=b}
    for batch in s['draws']:
        if batch['object'] in moves:moves[batch['object']]+=batch['count']
    entrant=max(moves,key=moves.get)
    for a in states:a['entrant']=entrant
    # Same rays and camera on exit/entry pair except where the restored
    # object itself changes a receiver. One abrupt lateral cut, then a
    # radiometric-only change and a return to state zero.
    near=copy.deepcopy(states[1]);near['eye']=(np.array(near['eye'])+.40*np.array(near['right'])).tolist()
    far=copy.deepcopy(near)
    far['offsets'][entrant]=(-2000*np.array(far['forward'])).tolist()
    tint=copy.deepcopy(near);tint['tint']=[1,.62,.75]
    for j,lamp in enumerate(tint['lights']):lamp['power']=(np.array(lamp['power'])*(.6+j)).tolist()
    run.put(p/'frames.json',states+[near,far,near,tint,states[0]])
    log('entrant',entrant,moves[entrant]//3,'triangles')
    return digest,entrant
def power():
    s=run.power()
    return s.splitlines()[0].split("'")[1]+re.search(r'(\d+)%',s)[0]
def launch(d,k,n=4,audit=False,capture=False,first=0,compile_only=False,split=False):
    make=time.perf_counter()
    aligned=int(k[0] in 'UVWXYZ')
    src=f'#define COHERENT {aligned}\n#define MODE {modes[k[0]]}\n#define SITES {int(k[1:])}\n#define AUDIT {int(audit)}\n'
    (d/'shader').write_text(src+(d/'source').read_text())
    synthesis=1000*(time.perf_counter()-make)
    begin=power();t=time.perf_counter()
    p=subprocess.run([d/'app',d/'sphere',d/'shader',str(modes[k[0]]),str(-1 if compile_only else n),str(int(audit)),str(int(capture)),
                      str(int(k[0]=='B')),str(first)],cwd=d,env={**os.environ,**({"HOST_SPLIT":"1"} if split else {})},text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    wall=1000*(time.perf_counter()-t)
    log(k,'wall',round(wall,2),begin)
    need(p.returncode==0,p.stdout[-5500:])
    if compile_only:return
    vals=lambda tag:[line.split()[1:] for line in p.stdout.splitlines() if line.startswith(tag+' ')]
    rows=np.asarray(vals('frame'),dtype=float)
    need(len(rows)==n and np.array_equal(rows[:,0],np.arange(first,first+n)),'frames')
    setup=vals('setup')[0];log('device',' '.join(setup[:-6]))
    duration=np.diff(np.r_[rows[0,1],rows[:,6]])/1000
    need(np.all(duration>0),'clock')
    start=np.array(setup[-6:],float)/1000
    start[4:]/=1000
    stages=np.r_[start,rows[0,1]/1000,rows[0,6]/1000,rows[:,2:6].mean(0)/1000,
                 rows[:,7:10].mean(0)/1000,rows[:,10:12].max(0)/1e6,wall]
    stages=np.r_[stages,np.array(vals('copy')[0],float)/[1000,1e6],synthesis]
    shape=re.findall(r'domain_compile_us=([.0-9]+) triangles=(\d+) patches=(\d+) sides=\d+ roots=(\d+) nodes=(\d+)',p.stdout)
    need(len(shape)==(n if k[0]=='B' else int(modes[k[0]]!=0)),'structural compile count')
    stages=np.r_[stages,np.asarray(shape[0],float)/[1000,1,1,1,1] if shape else np.zeros(5)]
    if split:
        v=np.asarray(vals('split'),float);need(v.shape==(n,2),'split')
        return v.mean(0)/1000,duration.mean()
    stats0=np.asarray(vals('audit'),dtype='i8')
    if audit:need(stats0.shape==(n,64),'audit')
    return duration,stages,begin+'/'+power(),stats0
def timing(d,keys,rows):
    samples={k:[] for k in keys}
    for order in (keys,keys[::-1]):
        for k in order:samples[k].append(launch(d,k))
    for k,pair in samples.items():
        (a,u,p,_),(b,v,q,_)=pair
        t=np.r_[a,b];s=(u+v)/2;s[15:17]=np.maximum(u[15:17],v[15:17])
        names='library assets blas assembly atlasMB historyMB startup first update bind encode wait cameraGPU prepareGPU evaluateGPU metalMB rssMB process copy_ms copyMB variant_ms structure triangles patches groups nodes'.split()
        rows[k].update(zip(names,s.round(6)))
        rows[k].update(ms=t.mean(),fps=1000/t.mean(),p50=np.percentile(t,50),p95=np.percentile(t,95),p99=np.percentile(t,99),
                       afterFirst=np.mean(np.r_[a[1:],b[1:]]),run1=a.mean(),run2=b.mean(),power1=p,power2=q)
        for life in (64,3600):
            ms=t.mean()+(s[17]-4*t.mean()+s[20])/life
            rows[k].update({f'life{life}ms':ms,f'life{life}fps':1000/ms})
    # Extra states include emergency rediscovery, entering geometry and a
    # radiometric change. Keep this clock separate from normal motion.
    for k in ('H64','N64','A64','C64','B64','K64','J64','I64'):
        t,_,_,_=launch(d,k,9)
        rows[k].update(edit_ms=t.mean(),edit_fps=1000/t.mean(),
                       cut_ms=t[4],away_ms=t[5],entry_ms=t[6],tint_ms=t[7],back_ms=t[8])
def compile_truth(d):
    if not (d/'truth').exists():
        subprocess.run(['c++','-std=c++17','-O3',d/'truth.cpp','-o',d/'truth'],check=True)
def replay(d,i,p,rounded=False):
    scene=run.load(d/'sphere/scene.json');states=run.load(d/'sphere/frames.json')
    # Preserve uploaded vertex and translation floats separately until
    # double addition. Also check disputed geometry with a rounded world sum.
    v=np.fromfile(d/'sphere'/scene['vertices'],'<f4').reshape(-1,8)[:,:3].astype('<f8')
    ix=np.fromfile(d/'sphere'/scene['indices'],'<u4')
    with (d/'mesh').open('wb') as out:
        for b in scene['draws']:
            shift=np.asarray(states[i]['offsets'][b['object']],dtype='<f4')
            a=v[ix[b['first']:b['first']+b['count']]]+shift
            (a.astype('<f4').astype('<f8') if rounded else a).tofile(out)
    aggregate=np.zeros((10,6),dtype='i8')
    result=subprocess.check_output([d/'truth',d/'mesh',p],text=True)
    for line in result.splitlines():
        tag,*parts=line.split()
        if tag=='check':aggregate[int(parts[0])]+=np.array(parts[1:],dtype='i8')
        else:log('CPU',i,line)
    return aggregate
def checks(v):
    return dict(zip('records overlap hardwareWrong wrongOpen wrongDark supportWrong'.split(),v))
def diagnose(d,rows):
    compile_truth(d)
    for k in ('N64','F64','A64','K64','J64','I64'):
        _,_,_,data=launch(d,k,2,audit=2)
        rows[k+'-allSites']={name:int(data[:,j].sum()) for j,name in stats.items() if j not in (13,14,47)}
        for i in range(2):
            p=d/f'disputes-{i}.bin'
            need(data[i,63]==data[i,7]+data[i,8],'dispute record count')
            if not data[i,63]:continue
            v=replay(d,i,p)[9];need(v[0]==data[i,63],'dispute replay')
            rounded=replay(d,i,p,True)[9]
            a=np.fromfile(p,'<f4').reshape(-1,8)[0];px=int(a[7]);p.unlink()
            rows[k+f'-dispute{i}']=dict(**checks(v),roundedSupportWrong=rounded[5],site=f'{i} {px%3840} {px//3840}',originSegment=' '.join(map(str,a[[0,1,2,4,5,6]])))
    for k in ('F64','P64','L64','R64','C64','D64','O64','A64','K64'):
        (base,extra),ms=launch(d,k,split=True)
        rows[k].update(splitBaseGPU=base,splitExtraGPU=extra,split_ms=ms,split_fps=1000/ms)
def frame(d,i):
    p=d/f'host-{i}.rgba'
    a=np.fromfile(p,'u1').reshape(2160,3840,4)
    p.unlink();need(np.all(a[:,:,3]==255),'opaque output')
    return a[:,:,:3].copy()
def metrics(row,a,b):
    score(row,a,b)
    row['tier']=int(np.all([row[k] for k in 'spatial motion tile tileMotion crop cropMotion cropPeak'.split()]<=gates,axis=1).sum())
def truth(d,rows,images):
    compile_truth(d)
    states=run.load(d/'sphere/frames.json')
    aggregate=np.zeros((10,6),dtype='i8')
    targets=[]
    for i,state in enumerate(states):
        p=d/f'sites-{i}.bin'
        aggregate+=replay(d,i,p)
        if i in (0,6):
            sites=np.fromfile(p,'<f4').reshape(-1,8)
            code=sites[:,3].astype('i4')
            keep=sites[(code&(32 if i==0 else 64))!=0]
            if len(keep):
                pixels=keep[:,7].astype('i4')
                good=(pixels%3840>=2)&(pixels%3840<=3837)&(pixels//3840>=2)&(pixels//3840<=2157)
                if good.any():
                    px=int(np.median(pixels[good]))
                    px=int(pixels[good][np.argmin(abs(pixels[good]-px))])
                    targets.append((i,px%3840,px//3840))
        p.unlink()
    for k,v in enumerate(aggregate):
        rows['double-'+str(k)]=checks(v)
    # New physical spot checks chosen from actual visibility, independent of RGB.
    for i,px,py in targets:
        left=max(2,min(3598,px-120));top=max(2,min(1918,py-120))
        poses=(0,1) if not i else (5,6)
        ref=x.cycles(d,128,False,(left,top),True,poses=poses)
        pred=np.stack([images['A64',j][top:top+240,left:left+240] for j in poses])
        err=pred.astype('f4')-ref[:,0]
        split=(ref[:,1].astype('f4')-ref[:,2])/2
        rgb=lambda a:' '.join(map(str,a[...,py-top,px-left,:].ravel()))
        rows['thin-reference' if not i else 'entry-reference']=dict(site=f'{i} {px} {py}',host=rgb(pred),cycles=rgb(ref),
            crop=run.pair_rms(err)[0],cropMotion=run.pair_rms(err)[1],split=run.pair_rms(split)[0],splitMotion=run.pair_rms(split)[1])
def report(d,a,rows):
    u,v=x.box[a.scene]
    (d/'cycles.py').write_text(x.adapter(False))
    full=x.cycles(d,16,False,reference=True)
    crop=x.cycles(d,64,False,(u,v),True)
    rows['noise']={}
    metrics(rows['noise'],(full[:,1].astype('f4')-full[:,2])/2,(crop[:,1].astype('f4')-crop[:,2])/2)
    panels={};overview=[];fresh={};images={}
    for k in ('H64','N64','F64','P64','L64','R64','C64','D64','O64','A64','B64','K64','J64','I64','U64','V64','W64','X64','Y64','Z64'):
        n=2 if k in ('D64','O64','U64','V64','W64','X64','Y64','Z64') else 9
        # Use ordinary production compilation for all equality checks.
        t,_,_,_=launch(d,k,n,capture=True)
        current=[];peak=changed=0
        if k=='H64':hashes=[]
        if k in ('A64','B64','C64','K64'):fresh[k]=[]
        for i in range(n):
            im=frame(d,i);h=hashlib.sha256(im).digest()
            if i<2:
                current.append(im)
                if k in ('N64','A64','K64','J64','I64'):images[k,i]=im if h!=hashes[i] else images['H64',i]
                if k[0] in 'UVWXYZ':
                    key={'U':'H64','V':'N64','W':'A64','X':'K64','Y':'J64','Z':'I64'}[k[0]]
                    change=abs(im.astype('i2')-images[key,i]).max(2)
                    rows[k]['orderPeak']=max(int(change.max()),int(rows[k].get('orderPeak',0)))
                    rows[k]['orderChanged']=int(rows[k].get('orderChanged',0))+int(np.count_nonzero(change))
            if k=='H64':
                hashes.append(h);images[k,i]=im
            elif h!=hashes[i]:
                diff=abs(im.astype('i2')-images['H64',i]).max(2)
                if diff.max()>peak:
                    y,x0=map(int,np.unravel_index(diff.argmax(),diff.shape))
                    peak=int(diff.max());rows[k]['site']=f'{i} {x0} {y}'
                changed+=int(np.count_nonzero(diff))
            if k=='A64' and i in (5,6):images[k,i]=im if h!=hashes[i] else images['H64',i]
            if k in fresh:fresh[k].append(h)
            if i==8:rows[k]['returnExact']=int(own==h)
            if i==0:own=h
        pair=np.stack(current);local=pair[:,v:v+240,u:u+240]
        metrics(rows[k],pair.astype('f4')-full[:,0],local.astype('f4')-crop[:,0])
        rows[k].update(changed=changed,peak=peak,frames=n)
        if k in ('H64','A64'):panels[k]=local.copy()
        if k=='A64':
            for im in current:
                thumb=Image.fromarray(im).resize((480,270),Image.Resampling.LANCZOS)
                ImageDraw.Draw(thumb).rectangle((u//8,v//8,(u+240)//8,(v+240)//8),outline='#ffbc42')
                overview.append(thumb)
        if k in ('N64','F64','P64','L64','R64','C64','A64','K64','J64','I64'):
            _,_,_,counts=launch(d,k,9,audit=True)
            for label,part in [('early',counts[:4]),('cut',counts[4:5]),('away',counts[5:6]),('entry',counts[6:7]),('tint',counts[7:8]),('back',counts[8:])]:
                rows[k+'-'+label]={name:int(part[:,i].sum()) for i,name in stats.items()}
        if k=='A64':truth(d,rows,images)
        if k in ('J64','I64'):
            compile_truth(d)
            records=[]
            for i in range(9):
                p=d/f'sites-{i}.bin'
                records.append(replay(d,i,p));p.unlink()
            for j,values in enumerate(np.sum(records,axis=0)):rows[k+'-double-'+str(j)]=checks(values)
        log('image',k,rows[k]);M.table(a.table,rows)
    for k in ('B64','C64','K64'):
        rows[k]['differentFromAFrames']=sum(x!=y for x,y in zip(fresh[k],fresh['A64']))
    for k in ('H16','N16','C16','A16','K16'):
        launch(d,k,2,capture=True)
        pair=np.stack([frame(d,i) for i in range(2)])
        if k=='H16':ordinary=pair
        diff=abs(pair.astype('i2')-ordinary).max(3)
        metrics(rows[k],pair.astype('f4')-full[:,0],pair[:,v:v+240,u:u+240].astype('f4')-crop[:,0])
        rows[k].update(changed=int((diff>0).sum()),peak=int(diff.max()),frames=2)
    path=d/'sphere/frames.json';states=run.load(path)
    try:
        run.put(path,[states[0]]*3)
        for k in ('H64','N64','F64','A64','K64','J64','I64'):
            launch(d,k,3,capture=True)
            frames=[hashlib.sha256(frame(d,i)).digest() for i in range(3)]
            rows[k]['samePoseHashes']=len(set(frames))
            rows[k]['samePoseHardwareFrames']=frames.count(hashes[0])
    finally:run.put(path,states)
    M.table(a.table,rows)
    if a.plate:
        panels['Cycles']=crop[:,0]
        frames=[]
        for i in range(2):
            image=Image.new('RGB',(768,600),'#101827');draw=ImageDraw.Draw(image)
            image.paste(overview[i],(12,12))
            def text(x,y,s,n=16):draw.text((x,y),s,font=f.sf.font(n),fill='#eff4fb')
            text(510,30,dict(first='Grey & White',town='Truck Town',second='Country Kitchen',sponza='Sponza')[a.scene],21)
            text(510,78,'Independent Metal host')
            text(510,106,'Native 3840 × 2160')
            text(510,134,'64 directions per sphere')
            text(510,162,f'State {i} of 0 → 1, held for 1 s')
            text(510,204,'Reduced overview at left')
            text(510,232,f'1:1 crop at ({u}, {v})')
            for j,(label,key) in enumerate([('Ordinary hardware','H64'),('Compiled support','A64'),('Cycles CPU, 128 paths','Cycles')]):
                text(12+252*j,307,label)
                image.paste(Image.fromarray(panels[key][i]),(12+252*j,340))
            frames.append(image)
        frames[0].save(a.plate,save_all=True,append_images=frames[1:],duration=1000,loop=0)
        with Image.open(a.plate) as read:
            need(read.n_frames==2,'animation')
            for i in range(2):
                read.seek(i);need(read.convert('RGB').tobytes()==frames[i].tobytes(),'decode')
def review(scene,path):
    rows={r.pop('mode'):r for r in run.read(path)}
    anchors={'first':'9.43/106.08 832.47/1.20','town':'8.31/120.35 703.14/1.42',
             'second':'10.23/97.78 960.02/1.04','sponza':'9.18/108.99 1414.66/0.71'}
    print(scene,'prior Godot point and Cycles 8 ms/FPS',anchors[scene],'unmatched optics or endpoint')
    print('ms/FPS, H/time, previous N/time, early tier, peak vs H. Timings alone imply no equivalent accuracy.')
    for k,r in rows.items():
        if not r['ms']:continue
        t=float(r['ms']);fps=float(r['fps'])
        need(abs(t*fps-1000)<1e-4 and abs(t-.5*(float(r['run1'])+float(r['run2'])))<1e-5,'clock '+k)
        need(r['packet'].startswith(inputs[scene]),'scene '+k)
        print(k,f'{t:.2f}/{fps:.2f}',*[round(float(rows[b+k[1:]]['ms'])/t,3) for b in 'HN'],r['tier'],r['peak'])
    totals=[]
    for k in 'NFAKJI':
        r=rows[k+'64-allSites'];n=sum(int(r[stats[j]]) for j in range(7))
        bad=int(r['falseOpen'])+int(r['falseDark'])
        need(bad==sum(int(v['records']) for key,v in rows.items() if key.startswith(k+'64-dispute')),'missing disputes')
        totals.append(n)
        print(k,'admitted',n,'fallback',r['fallback'],'hardware conflicts',bad,'same-pose distinct',rows[k+'64']['samePoseHashes'])
    if len(set(totals))!=1:print('WARNING differing admitted counts')
    for k in ('thin-reference','entry-reference'):
        print(k,rows.get(k,{}).get('site','missing'))
    print('Independent double disagreements on supplied answers',rows['double-9']['supportWrong'])
def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['compile','smoke','time','audit','images','all','review'])
    p.add_argument('scene',choices=inputs,default='first',nargs='?')
    p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    p.add_argument('--exe',type=Path)
    p.add_argument('--packet',type=Path)
    p.add_argument('--table',type=Path)
    p.add_argument('--plate',type=Path)
    p.add_argument('--modes',default='H16 N16 C16 A16 K16 H64 N64 F64 P64 L64 R64 C64 D64 O64 A64 B64 K64 J64 I64 U64 V64 W64 X64 Y64 Z64')
    a=p.parse_args();keys=a.modes.split()
    if a.action=='review':return review(a.scene,a.table or here/f'native_{a.scene}.csv')
    started=time.perf_counter()
    src=build(d,a.src,a.exe);buildMs=1000*(time.perf_counter()-started);log('source',src)
    if a.action=='compile':
        for k in keys:launch(d,k,compile_only=True,audit=k.startswith(('P','A')))
        return
    digest,entrant=packet(d,a.scene,a.packet)
    if a.action=='smoke':
        for k in keys:
            t,s,_,q=launch(d,k,2,audit=True,capture=True)
            log(t,s,q.sum(0))
            for i in range(2):log('mean',frame(d,i).mean())
        return
    need(a.table,'--table')
    need(not a.exe,'use the measured source build for recorded trials')
    rows={r.pop('mode'):r for r in run.read(a.table)} if a.table.exists() else {}
    for k in keys:
        row=rows.setdefault(k,dict(source=src,packet=digest,entrant=entrant,buildMs=buildMs if not a.exe else None))
        need(row['source']==src and row['packet']==digest,'different build or packet')
    if a.action in ('time','all'):
        timing(d,keys,rows);M.table(a.table,rows)
    if a.action in ('audit','all'):diagnose(d,rows);M.table(a.table,rows)
    if a.action in ('images','all'):report(d,a,rows)
if __name__=='__main__':sys.exit(scratch.managed(main))
