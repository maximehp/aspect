"""Rebuild the independent direct screen. Only aggregates and optional review plates survive."""
import sys
sys.dont_write_bytecode=True
import argparse,shutil,re,hashlib
from pathlib import Path
from PIL import Image, ImageDraw
from collective import run,comparison,need,np,log,scratch,M,options,f
from collective_external import score
import external_ray as x,external_current,visibility_transfer as transfer

labels=dict(S='World rays',N='Previous 36',L='Persistent 46',E='Automatic',Q='Strict',V='Visibility',
            M='Material',T='Tile visibility',P='Prefix',D='Forced chain',B='Prefix retained',W='Shared walk',H='Two deferred',A='Eight deferred',R='Policy + near-side',K='Pruned traversal',C='Clipped support',F='Near-side support',Y='Chain visibility',Z='Chain policy')
walk=dict(B='prefix',W='stream',H='tight',A='pack',K='prune',C='clip',F='shell')
chain=dict(Y='visibility',Z='auto',D='fixed')
policies=dict(E=1,Q=2,V=3,M=4,P=5,D=4,T=7,R=1,Y=4,Z=4)
limits=np.array([[15,20,65,85,22,28,255],[9,12,48,60,12,15,192],
                 [7,10,40,50,8,10,128],[6.8,10,40,50,6,8,96]])
def init(d,a):
    x.packet(d,a.scene,False,a.packet)
    need(comparison.fingerprint(run.inputs(d/'sphere')).startswith(external_current.inputs[a.scene]),'packet drift')
    run.build(d/'engine')
    source=comparison.fingerprint(run.files(d/'engine'))
    log('current',source)
    for k in a.modes:
        flags=options((k if k in 'SL' else 'N')+'64')
        if k in policies:flags+=' --optical-policy '+str(policies[k])
        if k in chain:
            import policy_bits
            e=exe(d,k).parent
            shutil.copytree(d/'engine',e)
            policy_bits.patch(e,chain[k])
        if k in walk or k=='R':
            e=exe(d,k).parent
            if k in walk:transfer.before(e,d/'engine',walk[k])
            else:
                shutil.copytree(d/'engine',e)
                transfer.shared_walk.patch(e,'shell')
            transfer.M.cached_build(['sh',e/'build.sh'],check=True)
        run.MODES[k]=flags
    return source
def exe(d,k):return (d/('old'+k if k in walk or k in chain or k=='R' else 'engine'))/'world'

def invoke(*args,**kwargs):
    inherited=run.verify_profile
    def verify(flags,text,packet):
        inherited(flags,text,packet)
        if '--optical-policy' in flags:
            need('optical_policy='+flags[flags.index('--optical-policy')+1]+'\n' in text,'policy selection')
        need('reflection=0'  in text and 'glass=0' in text and 'indirect=disabled' in text,'direct contract')
    run.verify_profile=verify
    try:
        return run.invoke(*args,**kwargs)
    finally:run.verify_profile=inherited

def clocks(d,modes,rows):
    times={k:[] for k in modes}
    for order in (modes,modes[::-1]):
        for k in order:
            p=d/'rate';c={}
            q=invoke(exe(d,k),d/'sphere',k,4,0,p,counters=c)
            frames=run.read(p/'frames.csv')
            launch=float(frames[0]['begin_us'])/1000
            dt=np.diff([launch]+[float(z['done_us'])/1000 for z in frames])
            need(abs(dt.mean()-q['mean'])<1e-5,'clock')
            powers='/'.join(t.splitlines()[0].split("'")[1]+' '+re.search(r'(\d+)%',t)[0] for t in q['power'])
            times[k].append((dt,powers,[q['gpu'],q['update'],q['launch_first'],launch,
                            c.get('domain_compile_us',0)/1000,q['metal']/1e6,q['rss']/1e6]))
            log('pass',k,dt.mean(),powers)
            shutil.rmtree(p)
    for k,((a,p,u),(b,q,v)) in times.items():
        t=np.r_[a,b];s=np.array([u,v])
        keys='ms fps p50 p95 p99 run1 run2 gpu update first startup compile metal rss'.split()
        values=[t.mean(),1000/t.mean(),*np.percentile(t,[50,95,99]),a.mean(),b.mean(),
                *s.mean(0)[:5],*s.max(0)[5:]]
        rows[k].update(zip(keys,np.round(values,6)))
        prep=s[:,3].mean()
        rows[k].update(power1=p,power2=q,steady=(t[1:4].sum()+t[5:].sum())/6)
        for n in (64,3600):
            estimate=t.mean()+prep/n
            rows[k][f'launch{n}_ms']=round(estimate,5)
            rows[k][f'launch{n}_fps']=round(1000/estimate,5)

def metrics(row,a,b):
    score(row,a,b)
    row['tier']=int(np.all([row[k] for k in 'spatial motion tile tileMotion crop cropMotion cropPeak'.split()]<=limits,axis=1).sum())
    row['tileXY']=' '.join(map(str,run.worst(run.tile(a))[1:]))
def text(draw,xy,s,n=16):draw.text(xy,s,fill='#edf4f6',font=f.sf.font(n))
def pictures(d,a,rows):
    code=x.replace(x.adapter(False),'    r.use_crop_to_border=True', '''    # Guard rows or columns can come from one side at a film edge.
    lo=max(0,min(3840-244,x-2))
    top=max(0,min(2160-244,y-2))
    r.border_min_x=(lo+.25)/3840
    r.border_max_x=min(1,(lo+244.25)/3840)
    r.border_min_y=(2160-top-244+.25)/2160
    r.border_max_y=min(1,(2160-top+.25)/2160)
    r.use_crop_to_border=True''')
    (d/'cycles.py').write_text(code)
    full=x.cycles(d,16,False,reference=True)
    u,v=x.box[a.scene];crop=x.cycles(d,64,False,clip=(u,v),reference=True)
    rows['split']={}
    metrics(rows['split'],(full[:,1].astype('f4')-full[:,2])/2,(crop[:,1].astype('f4')-crop[:,2])/2)
    patches={};sites={};panels={};overview=[]
    for k in 'N'+a.modes.replace('N',''):
        p=d/'capture'
        images=np.stack(list(invoke(exe(d,k),d/'sphere',k,4,0,p,(0,1)).values()))
        shutil.rmtree(p)
        if k=='N':base=images
        featured=next((v for v in 'FCKH' if v in a.modes),'H')
        if k in 'NE' or k==featured:panels[labels[k]]=images[:,v:v+240,u:u+240].copy()
        if k==featured:
            for rgb in images:
                view=Image.fromarray(rgb).resize((480,270),Image.Resampling.LANCZOS)
                ImageDraw.Draw(view).rectangle((u//8-1,v//8-1,(u+240)//8,(v+240)//8),outline='#ffc64a')
                overview.append(view)
        r=rows[k]
        r['rgb_pair_sha256']=hashlib.sha256(np.ascontiguousarray(images)).hexdigest()
        metrics(r,images.astype('f4')-full[:,0],images[:,v:v+240,u:u+240].astype('f4')-crop[:,0])
        delta=abs(images.astype('i2')-base).max(-1)
        j=tuple(map(int,np.unravel_index(delta.argmax(),delta.shape)))
        pose,y,z=j
        r.update(changed=int((delta>0).sum()),over32=int((delta>32).sum()),peak=delta[j],
                 site=f'{pose} {z} {y}',rgb=' '.join(map(str,np.r_[base[j],images[j]])))
        if k in 'EQWHARKCFYZD' and delta[j]:
            left=max(0,min(3600,z-120));top=max(0,min(1920,y-120))
            if 0<=z-left<240 and 0<=y-top<240:
                key=pose,left,top
                if key not in patches:patches[key]=x.cycles(d,256,False,(left,top),True,poses=(pose,))[0]
                ref=patches[key];rgb=ref[:,y-top,z-left]
                r['cpu']=' '.join(map(str,rgb.ravel()))
                b=abs(base[j].astype(int)-rgb[0]).max()
                t=abs(images[j].astype(int)-rgb[0]).max()
                r['veto']=int(t>32 and b<=32)
                if a.plate:
                    pair=tuple(im.copy() for im in
                        [base[pose,top:top+240,left:left+240],images[pose,top:top+240,left:left+240],ref[0]])
                    key=j,hashlib.sha256(pair[1]).digest()
                    if key not in sites:sites[key]=([],j,z-left,y-top,pair)
                    sites[key][0].append(labels[k])
        log('metrics',k,r)
        M.table(a.table,rows)
    if not a.plate:return
    name='Grey & White' if a.scene=='first' else 'Sponza'
    panels['Cycles CPU 128']=crop[:,0]
    frames=[]
    for pose in range(2):
        im=Image.new('RGB',(992,624),'#101827');draw=ImageDraw.Draw(im)
        if overview:im.paste(overview[pose],(7,8))
        text(draw,(510,18),name,25)
        text(draw,(510,58),'Native 3840 × 2160   /   direct spherical lighting',18)
        text(draw,(510,94),f'Left, {labels[featured].lower()}. Reduced overview for location.')
        text(draw,(510,124),f'Below, native pixels from ({u}, {v}) at display exposure.')
        text(draw,(510,154),f'Pose {pose} of two. Held for 1 s each for inspection.')
        text(draw,(510,194),'Crop error against independent Cycles, both poses')
        text(draw,(510,219),'RMS display codes    /    signed motion RMS')
        text(draw,(510,245),'Reference split    %.2f    /    %.2f'%(rows['split']['crop'],rows['split']['cropMotion']))
        index={labels[k]:rows[k] for k in a.modes}
        for i,(label,pair) in enumerate(panels.items()):
            text(draw,(10+246*i,299),label)
            im.paste(Image.fromarray(pair[pose]),(7+246*i,327))
            score=index.get(label)
            if score:text(draw,(10+246*i,581),'%.2f    /    %.2f'%(score['crop'],score['cropMotion']))
            else:text(draw,(10+246*i,581),'Reference, two 64-path draws')
        frames.append(im)
    frames[0].save(a.plate,save_all=True,append_images=frames[1:],duration=1000,loop=0)
    with Image.open(a.plate) as im:
        need(im.n_frames==2,'missing state')
        for j in range(2):
            im.seek(j);need(im.convert('RGB').tobytes()==frames[j].tobytes(),'decode')
    if not sites:return
    im=Image.new('RGB',(952,96+285*len(sites)),'#101827');draw=ImageDraw.Draw(im)
    text(draw,(12,10),name+'    /    largest display change from method 36 for each candidate',21)
    text(draw,(12,38),'Native 3840 × 2160, guard-cropped at 1:1. Numbers are RGB at the marked pixel. No exposure change.')
    for i,s in enumerate(('Previous 36','Candidate','Cycles CPU 512')):text(draw,(192+250*i,66),s)
    for i,(names,j,x0,y0,pair) in enumerate(sites.values()):
        y=96+285*i
        for num,label in enumerate(names):text(draw,(12,y+22*num),label,16)
        text(draw,(12,y+22*len(names)+3),f'Pose {j[0]}')
        text(draw,(12,y+22*len(names)+25),f'({j[2]}, {j[1]})')
        for col,arr in enumerate(pair):
            x0c=192+250*col
            im.paste(Image.fromarray(arr),(x0c,y))
            draw.rectangle((x0c+x0-5,y+y0-5,x0c+x0+5,y+y0+5),outline='#f5ba43')
            text(draw,(x0c,y+245),str(arr[y0,x0].tolist()))
    im.save(a.plate.with_name(a.plate.stem+'-sites.png'))

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scene',choices=['first','sponza'])
    p.add_argument('--packet',type=Path)
    p.add_argument('--modes',default='SNLEQVMTPWHAKCFYZRD')
    p.add_argument('--clock',help='subset to time in both orders, defaults to all')
    p.add_argument('--plate',type=Path)
    p.add_argument('--table',type=Path,required=True)
    a=p.parse_args()
    need(all(k in labels for k in a.modes) and len(set(a.modes))==len(a.modes),'invalid selector')
    init(d,a)
    need('N' in a.modes,'previous required')
    rows={k:dict(source=comparison.fingerprint(run.files(exe(d,k).parent)),flags=run.MODES[k]) for k in a.modes}
    clocks(d,a.modes if a.clock is None else a.clock,rows)
    M.table(a.table,rows)
    pictures(d,a,rows)
    M.table(a.table,rows)
if __name__=='__main__':sys.exit(scratch.managed(main))
