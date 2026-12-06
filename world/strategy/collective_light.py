"""World spherical aperture experiment. Run with World benchmark Python."""
import sys
sys.dont_write_bytecode=True
from finite import (np,Image,ImageDraw,ImageFont,json,math,run,need,common,prepare,ids,log,
                    subprocess,cycles,comparison,scratch,Path,re,argparse,shutil,rms,godot)

def modes(d):
    prepare(d)
    run.MODES["ray12"]=run.MODES["ray16"].replace("samples 16","samples 12")
    for n in (4,12,16,64):
        run.MODES['old'+str(n)]=run.MODES['ray'+str(n)]+' --camera-owner'
        run.MODES['opaque'+str(n)]=run.MODES['old'+str(n)]+' --emitter-opaque'
        run.MODES['cap'+str(n)]=run.MODES['opaque'+str(n)]+' --emitter-aperture'
        run.MODES['serial'+str(n)]=run.MODES['cap'+str(n)]+' --emitter-serial'
        run.MODES['class'+str(n)]=run.MODES['cap'+str(n)]+' --emitter-classify'

def audit(e,d):
    for i in ids:
        out=subprocess.check_output([e,*run.MODES['cap16'].split(),'--beam-audit','--scene',d/'sphere/scene.json','--out',d/f'a{i}','--start',str(i),'--count','1'],text=True)
        a=[int(re.search(rf' b{j}=(\d+)',out)[1]) for j in (19,20,*range(24,33))]
        log('audit',i,a,[int(re.search(rf' b{j}=(\d+)',out)[1]) for j in range(33,45)]);need(a[-2]==0,'incorrect classifier')

def capacity(e,d):
    # Temporary ablations on the same changing prefix. Compare the loose
    # first implementation, tighter support, and near-unbounded list.
    h=e.parent/'beams.h';m=e.parent/'aperture.metal';orig=h.read_text();shader=m.read_text()
    for n,coarse in ((24,True),(24,False),(48,False),(512,False)):
        h.write_text(orig.replace('apertureLimit=48',f'apertureLimit={n}'))
        m.write_text(shader.replace('if(all(U-a.x','if(false && (all(U-a.x').replace('> rb.y))continue','> rb.y)))continue').replace('if(any(max(f.x.xyz','if(false && (any(max(f.x.xyz').replace('f.z.xyz))>hi))continue','f.z.xyz))>hi)))continue') if coarse else shader)
        subprocess.run(['sh',e.parent/'build.sh'],check=True)
        tag=f'{n}-{coarse}'
        q=run.invoke(e,d/'sphere','serial16',8,0,d/tag)
        out=subprocess.check_output([e,*run.MODES['serial16'].split(),'--beam-audit','--scene',d/'sphere/scene.json','--out',d/('a'+tag),'--count','1'],text=True)
        a=[int(re.search(rf' b{j}=(\d+)',out)[1]) for j in (19,20,*range(24,33))]
        log('capacity',tag,q['mean'],q['fps'],q['gpu'],q['metal'],a)
    # This action runs last, on the disposable copy only.

def connected(e,d):
    fs=run.load(d/'sphere/frames.json')
    for f,original in zip(fs,run.load(run.W/'assets/town_view/frames.json')):f['ambient']=original['ambient']
    path=d/'onward.json';path.write_text(json.dumps(fs))
    for k in ('opaque4','cap4'):
        key='onward'+k
        run.MODES[key]=run.MODES[k].replace('--bypass','--surface-bounce 4 --donor-sky')
        q=run.invoke(e,d/'sphere',key,8,0,d/(key+'clock'),frames=path)
        log('onward',k,q['mean'],q['fps'],q['gpu'],q['metal'],[s.splitlines()[0] for s in q['power']])
        a=run.invoke(e,d/'sphere',key,2,0,d/key,[0,1],frames=path)
        pair=np.stack([a[i] for i in (0,1)]).astype(float)
        if k=='opaque4':control=pair
        else:log('connected change',run.pair_rms(pair-control),abs(pair-control).max())

def algebra():
    peak=0.
    for s in (.00011,.01,.125):
        c=math.sqrt(1-s*s)
        mu=c+(1-c)*(np.arange(32768)+.5)/32768
        w=np.sqrt(1-mu*mu)
        for a in s*np.linspace(-.999,.999,33):
            b=math.sqrt(1-a*a);y=math.sqrt(s*s-a*a)
            h=math.atan2(y,-a*c);t=y/c;u=t*t
            transverse=t*u*(2/3+u*(-4/5+u*(6/7-u*(8/9))))
            M=np.array([b*transverse,h*s*s+a*math.atan(t)])/(math.pi*s*s)
            phi=np.arccos(np.clip(-a*mu/(b*w),-1,1))
            numerical=2/(math.pi*(1+c))*np.array([np.mean(w*np.sin(phi)),np.mean(mu*phi)])
            peak=max(peak,float(np.max(abs(M-numerical))))
    log('normalized moment versus polar integration',peak)
    need(peak<3e-6,'moment integral')

def fixture(e,d):
    algebra()
    # A moving vertical knife behind the camera cuts an exterior sphere in
    # front of a normal-view receiver. Independent axial integration uses
    # the true near endpoint and displaced launch, including varying Fresnel.
    p=d/'knife';p.mkdir()
    v=[(x,y,4) for y in (-1,1) for x in (-1,1)]+[(0,-8,2),(0,8,2),(-8,0,2)]
    np.array([(*q,0,0,-1,0,0) for q in v],'<f').tofile(p/'vertices.bin')
    np.array([0,2,1,2,3,1,4,5,6],'<u4').tofile(p/'indices.bin')
    mat=dict(base=[1]*4,roughness=1,metallic=0,cutoff=-1,emissive=[0]*3)
    scene=dict(materials=[mat,mat.copy()],draws=[dict(first=0,count=6,material=0,object=0),dict(first=6,count=3,material=1,object=1)])
    (p/'scene.json').write_text(json.dumps(scene))
    edges=(-.3,-.12,0,.08,.21)
    fs=[dict(eye=[0,0,3.5],forward=[0,0,1],right=[.03,0,0],up=[0,.016875,0],tint=[1]*3,ambient=[0]*3,
             lights=[dict(position=[0,0,0],radius=.4,power=[10]*3)],offsets=[[0]*3,[edge,0,0]]) for edge in edges]
    (p/'frames.json').write_text(json.dumps(fs))
    # Midpoint polar cosine. At fixed cosine the visible azimuth fraction
    # is acos(clamp(edge/rho))/pi where rho is radius on the shutter plane.
    c=math.sqrt(.99);mu=c+(1-c)*(np.arange(65536)+.5)/65536
    t=4*mu-np.sqrt(.16-16*(1-mu*mu))
    rho=t*np.sqrt(1-mu*mu)*(2-.0003)/(t*mu-.0003)
    F=.04+.96*(1-np.sqrt((1+mu)*.5))**5
    L=20/(math.pi*.16)*(1-c)*mu*(1-F+F*.5/(mu+1))
    ref=[int(common.ref.display(np.mean(L*np.arccos(np.clip(x/rho,-1,1))/math.pi))) for x in edges]
    for k in ('opaque16','cap16'):
        im=run.invoke(e,p,k,len(fs),0,p/k,range(len(fs)))
        vals=[int(im[i][1080,1920,0]) for i in range(len(fs))]
        log('knife',k,vals,ref)
        if k=='cap16':need(np.max(abs(np.array(vals)-ref))<=1,'cap versus independent near-endpoint integral')
    scene['materials'][1].update(cutoff=.5,base=[1,1,1,0])
    (p/'scene.json').write_text(json.dumps(scene))
    run.MODES['masked']=run.MODES['old16']+' --emitter-aperture'
    im=run.invoke(e,p,'masked',1,2,p/'masked',[2])[2]
    need(abs(int(im[1080,1920,0])-ref[0])<=1,'masked shutter lost clearance')

def scatter(e,d):
    for k in ('serial16','cap16'):
        log('scatter split',k,common.split(e,d/'sphere',None,k,17,d/('scatter'+k)))
    for i in ids:
        def image(k):return run.invoke(e,d/'sphere',k,1,i,d/f'check{k}-{i}',[i])[i]
        cap=image('cap16');opaque=image('opaque16')
        need(np.array_equal(image('serial16'),cap),'changed admission output')
        need(np.array_equal(image('class16'),opaque),'changed classification-only output')
        log('cross-build RGB',i,run.digest(cap)[:16],run.digest(opaque)[:16])
    log('serial vs parallel all four native stores matched')

def timing(e,d):
    order=('old16','opaque4','cap4','opaque12','opaque16','class16','serial16','cap16','opaque64','cap64')
    for j,seq in enumerate((order,order[::-1])):
        for k in seq:
            path=d/(k+str(j));q=run.invoke(e,d/'sphere',k,64,0,path)
            rows=run.read(path/'frames.csv')
            dt=np.diff([float(rows[0]['begin_us'])]+[float(r['done_us']) for r in rows])/1000
            log(k,'ms fps p50/95/99 GPU update first Metal RSS power',dt.mean(),1000/dt.mean(),np.percentile(dt,[50,95,99]),q['gpu'],q['update'],q['launch_first'],q['metal'],q['rss'],[s.splitlines()[0] for s in q['power']])
    for k in ('opaque16','cap16','opaque64','cap64'):
        log('split',k,common.split(e,d/'sphere',None,k,17,d/('split'+k)))

def images(e,d):
    if not (d/'godot').exists():godot(d,d/'godot',True)
    def read(k,i):
        if k=='godot':return run.rgb(d/f'godot/{i:06d}.png')
        p=d/f'img{k}-{i}'
        if not p.exists():return run.invoke(e,d/'sphere',k,1,i,p,[i])[i]
        return run.rgb(p/f'{i:06d}.png')
    for i in ids:
        need(np.array_equal(read('old16',i),read('opaque16',i)),'static opacity changed image')
        err=read('class16',i).astype(float)-read('opaque16',i)
        log('classification-only difference',i,rms(err),abs(err).max(),np.count_nonzero(err))
    modes=('godot','opaque4','cap4','opaque12','opaque16','class16','cap16','opaque64','cap64')
    # Find a native tile affected by the new operation before reading Cycles.
    delta=np.square(read('opaque16',0).astype('f4')-read('cap16',0))
    cost=delta.reshape(9,240,16,240,3).mean((1,3,4))
    y,x=[int(i)*240 for i in np.unravel_index(cost.argmax(),cost.shape)]
    x=min(max(x,3),3597);y=min(max(y,3),1917)
    log('affected crop',x,y,cost.max()**.5)
    for k in modes:
        for i in ids:read(k,i)
    # Locate a true one-edge admission before inspecting the independent
    # image. Instrument a disposable shader copy. This packet has no emissive
    # magenta. Require the diagnostic to identify real native samples.
    trace=d/'partial';shutil.copytree(e.parent,trace)
    m=trace/'finite.metal'
    s=m.read_text().replace('if(shape)return collective;', 'return shape==2?float3(1000,0,1000):float3(0);')
    s=s.replace('    #pragma clang loop unroll(disable)', '    return 0;\n    #pragma clang loop unroll(disable)')
    m.write_text(s)
    masks=[]
    for i in (0,1):
        v=run.invoke(trace/'world',d/'sphere','cap16',1,i,d/f'mark{i}',[i])[i]
        masks.append((v[...,0]>200)&(v[...,1]<10)&(v[...,2]>200))
    mask=np.stack(masks)
    need(0<mask.sum()<1000,'one-edge localization')
    costs=mask.sum(0).reshape(9,240,16,240).sum((1,3))
    py,px=[int(i)*240 for i in np.unravel_index(costs.argmax(),costs.shape)]
    px=min(max(px,3),3597);py=min(max(py,3),1917)
    log('one-edge pixels',mask.sum((1,2)),px,py)
    log('All World captures complete. Starting Cycles Metal references.')
    ref=cycles(d)
    for i in (0,31):
        truth=np.stack([ref[i],ref[i+1]],axis=1)
        log('split proxy',i,run.pair_rms((truth[1].astype(float)-truth[2])*.5))
        for k in modes:
            pair=np.stack([read(k,j) for j in (i,i+1)])
            q,_=run.measure(pair,truth)
            log(i,k,q['rms'],q['worst'],q['rgb'])
            if k.startswith('cap'):
                err=pair.astype(float)-np.stack([read('opaque'+k[3:],j) for j in (i,i+1)])
                log('paired',run.pair_rms(err),'peak',np.abs(err).max(),'pixels >2',int((np.abs(err).max(3)>2).sum()))
    crops=((960,1200),(x,y),(px,py))
    for (x,y) in dict.fromkeys(crops):
        truth=cycles(d,(x,y))
        split=np.stack([(truth[j][1].astype(float)-truth[j][2])*.5 for j in (0,1)])
        log('crop',x,y,'split',run.pair_rms(split))
        samples={'cycles':np.stack([truth[j][0] for j in (0,1)])}
        for k in modes:
            samples[k]=np.stack([read(k,j)[y:y+240,x:x+240] for j in (0,1)])
            diff=samples[k].astype(float)-samples['cycles']
            log('crop',k,run.pair_rms(diff))
            if (x,y)==(px,py):
                chosen=mask[:,y:y+240,x:x+240]
                union=chosen.any(0)
                log('one-edge',k,chosen.sum(),rms(split[chosen]),rms(diff[chosen]),rms(np.diff(diff,axis=0)[:,union]))
def details(e,d,plate):
    import finite
    if not (d/'godot').exists():godot(d,d/'godot',True)
    def read(k,i):
        if k=='godot':return run.rgb(d/f'godot/{i:06d}.png')
        p=d/f'img{k}-{i}'
        if not p.exists():return run.invoke(e,d/'sphere',k,1,i,p,[i])[i]
        return run.rgb(p/f'{i:06d}.png')
    diff=np.stack([np.abs(read('opaque4',i).astype(float)-read('cap4',i)) for i in (31,32)])
    t,y,x,c=map(int,np.unravel_index(diff.argmax(),diff.shape))
    log('late maximum',diff.max(),31+t,x,y,c)
    left=min(max(x-120,3),3597);top=min(max(y-120,3),1917)
    modes=('godot','opaque4','cap4','opaque16','cap16','cycles')
    if plate:
        im=Image.new('RGB',(1520,1135),'#14191f');draw=ImageDraw.Draw(im)
        font=ImageFont.truetype('/System/Library/Fonts/Supplemental/Arial.ttf',18)
        draw.text((14,10),'Truck Town    /    native 4K crops    /    direct illumination only    /    normal exposure',font=font)
        names=('Godot Fast point','Hardware sphere 4','Aperture + fallback 4','Hardware sphere 16','Aperture + fallback 16','Cycles sphere 512')
        for j,name in enumerate(names):draw.text((14+j*250,41),name,font=font)
    for n,(u,v,pair) in enumerate(((960,1200,(0,1)),(left,top,(31,32)))):
        finite.ids=pair
        try:truth=cycles(d,(u,v))
        finally:finite.ids=ids
        split=np.stack([(truth[i][1].astype(float)-truth[i][2])*.5 for i in pair])
        ref=np.stack([truth[i][0] for i in pair])
        log('detail',pair,u,v,'split',run.pair_rms(split))
        if n:log('peak site half split',split[t,y-v,x-u])
        if plate:
            title=('Moving penumbra' if not n else 'Largest four-direction change in frames 31 and 32')
            draw.text((14,72+n*520),title+f'    ({u}, {v})    /    frames {pair[0]} and {pair[1]}',font=font)
        for j,k in enumerate(modes):
            img=ref if k=='cycles' else np.stack([read(k,i)[v:v+240,u:u+240] for i in pair])
            log(k,run.pair_rms(img.astype(float)-ref),img[t,y-v,x-u] if n else '')
            if plate:
                for i,z in enumerate(img):im.paste(Image.fromarray(z.astype('u1')),(14+250*j,99+n*520+i*248))
    if plate:im.save(plate,quality=96,subsampling=0)
    # Recompile with an admission marker at the observed late regression.
    # A changed shader can perturb the contact itself. Retain this as a clue.
    i=31+t
    out=subprocess.check_output([e,*run.MODES['cap4'].split(),'--beam-audit','--scene',d/'sphere/scene.json',
                                 '--out',d/'late-audit','--start',str(i),'--count','1'],text=True)
    log('late audit',re.findall(r'b(?:20|2[4-9]|3[0-2])=\d+',out))
    log('late classification and opaque64',read('class4',i)[y,x],read('opaque64',i)[y,x])
    trace=d/'late-marker';shutil.copytree(e.parent,trace)
    m=trace/'finite.metal'
    s=m.read_text().replace('if(shape)return collective;',
        'return shape==2?float3(1000,0,1000):shape==1?float3(0,1000,0):shape==3?float3(1000,0,0):float3(0);')
    s=s.replace('    #pragma clang loop unroll(disable)', '    return 0;\n    #pragma clang loop unroll(disable)')
    m.write_text(s)
    log('recompiled marker',run.invoke(trace/'world',d/'sphere','cap4',1,i,d/'late-site',[i])[i][y,x])

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('actions',nargs='+',choices=('fixture','audit','connected','scatter','timing','images','details','replay','capacity'))
    p.add_argument('--plate',type=Path)
    a=p.parse_args()
    modes(d);run.build(d/'engine');e=d/'engine/world'
    log('source',comparison.fingerprint(run.files(e.parent)))
    for k in a.actions:
        if k=='details':details(e,d,a.plate)
        elif k not in ('replay','capacity'):globals()[k](e,d)
    if 'replay' in a.actions:
        import aperture_replay
        if 'capacity' in a.actions:shutil.copytree(e.parent,d/'ablation')
        aperture_replay.bench(e,d)
    if 'capacity' in a.actions:capacity(d/'ablation/world' if 'replay' in a.actions else e,d)
if __name__=='__main__':sys.exit(scratch.managed(main))
