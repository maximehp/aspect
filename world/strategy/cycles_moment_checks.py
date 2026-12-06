"""Early contribution diagnostics. Called inside cycles_positive's private run."""
from pathlib import Path
import hashlib
import cycles_adopt as c
from cycles_adopt import np,need,x,render
# Diagnostic capture clocks may overlap other diagnostics. Preserve
# shader/stage counters, image outcomes and the isolated rate rows only.
untimed="ms fps p50 p95 first afterFirst update launchFirst process rssMB cyclesMB excludingSync power explicitSync sceneBVH objectBVH map export".split()
def image(d,k,n,profile=True):
    r,z,_=render(d,k,n,2,True,profile)
    for column in untimed:r.pop(column,None)
    z=z[:,0]
    r.update(negative=int(np.any(z<0,axis=-1).sum()),minimum=float(z.min()),average=float(z.mean()),
             linearPair=hashlib.sha256(z).hexdigest())
    return r,z
def difference(r,a,b):
    e=a-b
    v=x.ref.display(a).astype('i2')-x.ref.display(b)
    r.update(linearRMS=c.rms(e),linearPeak=abs(e).max(),displayRMS=c.rms(v),displayMotion=c.rms(v[1]-v[0]),
             displayPeak=abs(v).max(),linearChanged=np.any(e!=0,axis=-1).sum())
def branch(d,a,rows,save):
    for k in ('branch','diskbranch','defaultbranch'):
        r,z=image(d,k,1,False)
        print(z.min(),z.max(),np.mean(z,axis=(0,1,2)),z.reshape(-1,3)[np.argmax(np.max(z,axis=-1))],np.sum(np.any(z!=np.rint(z),axis=-1)),flush=True)
        need(np.all(z==np.rint(z)) and np.min(z)>=0 and np.max(z)<=1,'branch film')
        sphere,disk,bad=z.sum((0,1,2),dtype='f8').astype('i8')
        rows[k]=dict(sphere=sphere,disk=disk,outsideTolerance=bad,linearPair=r['linearPair'])
        print(k,rows[k],flush=True);save()
        need((sphere>0 and disk==0) if k=='branch' else (sphere==0 and disk>0),'branch')
        del z
    for k in ('legacy','disk','stock'):
        r,z=image(d,k,1,False)
        if k=='legacy':base=z
        difference(r,z,base)
        rows['shape-'+k]=r
        print(k,r['displayRMS'],r['displayPeak'],r['linearChanged'],flush=True);save()
def algebra(d,a,rows,save):
    for k in ('stock','frozen','flip','thin','total','pick','safe','random','sum','less','guide'):
        r,z=image(d,k,1)
        if k=='stock':base=z
        if k=='frozen':other=z
        if k=='flip':
            e=rows['complement']={}
            difference(e,(z+other)*.5,base)
            print('complement',e,flush=True)
            del other
        difference(r,z,base)
        rows['check-'+k]=r
        print(k,r['shadowThreads'],r['negative'],r['average'],r['displayRMS'],flush=True);save()
        del z

def score(r,z,base,display,expected,scene,splitCrop):
    u,v=x.box[scene]
    shown=x.ref.display(z)
    crop=shown[:,v:v+240,u:u+240].copy()
    full,local=expected
    c.h.metrics(r,shown.astype('f4')-display[0],crop.astype('f4')-display[1])
    # Preserve a local failure witness in the independently reseeded
    # CPU crop. Values are selected after the fact and can be noise.
    error=crop.astype('i2')-display[1]
    i,y,x0,j=np.unravel_index(abs(error).argmax(),error.shape)
    r.update(cropSite=f'{i} {x0+u} {y+v} {j}',cropOutput=int(crop[i,y,x0,j]),
             cropTarget=int(display[1][i,y,x0,j]),cropSplit=float(abs(splitCrop[i,y,x0,j])))
    change=shown.astype('i2')-base[1]
    peak=abs(change).max(-1)
    site=np.unravel_index(peak.argmax(),peak.shape)
    r.update(displayChanged=np.count_nonzero(peak),displayPeak=peak.max(),
        displaySite=' '.join(map(str,site)) if peak.max() else '',
        displayMotion=c.rms(change[1]-change[0]),displayMotionPeak=abs(change[1]-change[0]).max())
    e=z-base[0]
    r.update(linearRMS=c.rms(e),linearMotion=c.rms(e[1]-e[0]),linearPeak=abs(e).max(),
             linearChanged=np.any(e!=0,axis=-1).sum())
    for label,d in [('full',z-full),('local',z[:,v:v+240,u:u+240]-local)]:
        r[label+'Linear']=c.rms(d)
        r[label+'LinearMotion']=c.rms(d[1]-d[0])
        r[label+'Signed']=float(d.mean(dtype='f8'))
    return crop

def compare(d,a,rows,save):
    full=render(d,'stock',16,2,True,seeds=(7081,7082))[1]
    local=render(d,'stock',64,2,True,seeds=(7081,7082),clip=x.box[a.scene])[1]
    # Same conventional CPU integrator, seeds and crop. Change shape only.
    import shutil
    if not (d/'disk').exists():shutil.copytree(d/'stock',d/'disk')
    prior=render(d,'disk',64,2,True,seeds=(7081,7082),clip=x.box[a.scene])[1]
    change=rows['shape-crop']={}
    difference(change,prior.mean(1),local.mean(1))
    mask=abs(x.ref.display(prior.mean(1)).astype('i2')-x.ref.display(local.mean(1)))
    i,y,x0,ch=np.unravel_index(mask.argmax(),mask.shape)
    change['displaySite']=f'{i} {x0+x.box[a.scene][0]} {y+x.box[a.scene][1]} {ch}'
    def split(z):return (x.ref.display(z[:,0]).astype('f4')-x.ref.display(z[:,1]))*.5
    change['crop']=c.rms(split(prior));change['cropMotion']=c.rms(np.diff(split(prior),axis=0))
    r=rows['split']={}
    c.h.metrics(r,split(full),split(local))
    for label,z in [('full',full),('local',local)]:
        delta=(z[:,0]-z[:,1])*.5
        r[label+'Linear']=c.rms(delta);r[label+'LinearMotion']=c.rms(delta[1]-delta[0])
    save()
    expected=full.mean(1),local.mean(1)
    display=tuple(map(x.ref.display,expected))
    splitCrop=split(local)
    del full,local,prior
    if a.component_table:
        # Reprice the previous native image against the corrected sphere
        # without changing the earlier disk table or its paid clocks.
        import component,shutil
        target=d/'new.csv'
        shutil.copyfile(a.component_table,target)
        component.physical(d/'host',a.scene,target,*display)
        for item in c.run.read(target):
            rows['native-'+item['mode']]={k:item[k] for k in 'pairRGB spatial motion tile tileMotion crop cropMotion cropPeak tier'.split()}
        save()
    for level in a.levels:
        crops={}
        for k in ['stock']+[v for v in a.kinds if v!='stock']:
            if f'{k}-{level}' not in rows and k!='stock':continue
            r,z=image(d,k,level)
            if k=='stock':base=(z,x.ref.display(z))
            crops[k]=score(r,z,base,display,expected,a.scene,splitCrop)
            print(k,level,r['shadowThreads'],r['negative'],r['spatial'],r['motion'],r['tier'],flush=True)
            rows[f'image-{k}-{level}']=r;save()
            if k=='forward' and (r['linearChanged'] or
                    int(r['forwardThreads'])!=int(rows[f'image-stock-{level}']['forwardThreads'])):
                rerun,other=image(d,'stock',level)
                score(rerun,other,base,display,expected,a.scene,splitCrop)
                rerun['againstForwardPeak']=abs(other-z).max()
                rerun['againstForwardLinear']=c.rms(other-z)
                rows[f'stock-control-{level}']=rerun;save()
                del other
            del z
        if a.plate and level=='8' and 'pick' in crops and 'arc' in crops:
            c.plate(a.plate,a.scene,[('Sphere stock 8',crops['stock']),('Chosen lamp 8',crops['pick']),
                                     ('Contact arc 8',crops['arc']),('CPU 64 + 64',display[1])])

def counts(d,a,rows,save):
    for k in ('checkpick','checktotal','checksum','checkpdf'):
        for level in a.levels:
            need(level!='adaptive','counter film changes stopping')
            r,z=image(d,k,level)
            v=z*int(level)
            need(np.min(v)>=0 and np.max(v)<=int(level)+.001 and np.allclose(v,np.rint(v),atol=.002,rtol=0),'counter film')
            n,b,u=np.rint(v).sum((0,1,2),dtype='f8').astype('i8')
            rows[f'{k}-{level}']=dict(calls=n,positiveOrFused=b,skipBothOrWrong=u,shadowThreads=r['shadowThreads'],specialized=r['specialized'])
            print(k,level,n,b,u,flush=True);save()
            need(n>0 and b>0,'empty proof counter')
            del r,z,v

def arccount(d,a,rows,save):
    groups={'admission':('classified','one','several'),
            'sign':('positive','negativeSign','bright'),
            'learncount':('selected','learned','minority')}
    for k,fields in groups.items():
        for level in a.levels:
            need(level!='adaptive','counter film changes stopping')
            r,z=image(d,k,level)
            z*=int(level)
            need(np.min(z)>=0 and np.max(z)<=int(level)+.001 and np.allclose(z,np.rint(z),atol=.002,rtol=0),'counter film')
            v=np.rint(z).sum((0,1,2),dtype='f8').astype('i8')
            rows[f'{k}-{level}']=dict(zip(fields,v),shadowThreads=r['shadowThreads'],specialized=r['specialized'])
            print(k,level,v,flush=True);save()
            del r,z

def proofrepeat(d,a,rows,save):
    terminalproof(d,a,rows,save,repeat=True)

def terminalproof(d,a,rows,save,repeat=False):
    # Retain original continuations. Changing film for a diagnostic must
    # never change adaptive stopping, so do this only on fixed 32.
    r,z=image(d,'guardcheck','32')
    z*=32
    need(z.min()>=0 and z.max()<=32 and np.all(z==np.rint(z)),'unclean terminal count')
    n,b,u=z.sum((0,1,2),dtype='f8').astype('i8')
    baseline=rows['image-stock-32'];candidate=rows['image-forward-32']
    record=rows['terminal-repeat' if repeat else 'terminal-count']=dict(culled=n,lamp0=b,lamp1=u,
        closestThreads=r['closestThreads'],forwardThreads=r['forwardThreads'],specialized=r['specialized'],
        difference=int(baseline['closestThreads'])-int(candidate['closestThreads']))
    print('terminal',record,flush=True);save()
    need(n>0 and b+u==0,'possible lost lamp')
    del z
    if repeat:return
    for level in a.levels:
        if level=='1':continue
        test=rows['image-forward-'+level]
        if float(test['linearPeak'])<=.001 and float(test['linearRMS'])<=1.e-5:continue
        # Locate the largest fresh discrepancy and compare within-route
        # order variation on both sides. No old full frame is required.
        values=[]
        for mode in ('stock','forward','forward','stock'):
            values.append(image(d,mode,level)[1])
        i=np.unravel_index(np.abs(values[0]-values[1]).argmax(),values[0].shape)
        codes=[int(x.ref.display(v[i])) for v in values]
        data=rows['terminal-site-'+level]=dict(site=' '.join(map(str,i)),
            values=' '.join(str(float(v[i])) for v in values),codes=' '.join(map(str,codes)))
        for name,j,k in [('between',0,1),('withinStock',0,3),('withinForward',1,2),('reverse',3,2)]:
            e=values[j]-values[k]
            data[name+'Peak']=float(abs(e).max())
            data[name+'RMS']=c.rms(e)
            data[name+'Over']=int((abs(e)>.001).sum())
        print(level,data,flush=True);save()
        del values,e
