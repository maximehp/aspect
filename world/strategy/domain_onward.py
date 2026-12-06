"""Secondary transport diagnostic on two real interiors. See DOMAIN_SCENE.md."""
import sys
sys.dont_write_bytecode=True
from domain_scene import prepare,crop
from finite import common,comparison,run,np,Path,need,json,subprocess,os,shutil,scratch,Image,ImageDraw,ImageFont,log
import argparse
here=Path(__file__).resolve().parent

def sp(d):
    import residual
    residual.packet(residual.fetch(d),d/'raw')
    sp_ready(d)

def sp_ready(d):
    frames=run.load(d/'raw/frames.json')[:8]
    for name in ('point','sphere'):
        p=d/name;p.mkdir()
        for f in run.inputs(d/'raw'):
            if f!='frames.json':
                (p/f).parent.mkdir(parents=True,exist_ok=True)
                shutil.copy2(d/'raw'/f,p/f)
        for frame in frames:
            for j,l in enumerate(frame['lights']):
                l['radius']=[.14,.23,.11,.4][j] if name=='sphere' else 0
        (p/'frames.json').write_text(json.dumps(frames))

def cycles(d,box,masked,depth=6):
    ref=common.ref
    src=ref.adapter(masked).replace("l.location=source['position']","l.location=source['position'];l.data.shadow_soft_size=source['radius']")
    marker='for i in a.indices:\n'
    src=src.replace(marker,f'c.max_bounces={depth}\n'+marker)
    src=src.replace('tint=list(tints[0].default_value),','radii=[l.data.shadow_soft_size for l in lights],tint=list(tints[0].default_value),')
    if box:
        y,x=box
        border=f'r.use_border=True;r.use_crop_to_border=False;r.border_min_x={(x-2)/3840};r.border_max_x={(x+242)/3840};r.border_min_y={1-(y+242)/2160};r.border_max_y={1-(y-2)/2160}'
        src=src.replace('for i in a.indices:\n',border+'\nfor i in a.indices:\n')
    need('l.data.shadow_soft_size=source' in src and (not box or border in src),'reference changed')
    p=d/'ref.py';p.write_text(src)
    out=d/(('crop' if box else 'full')+('' if depth==6 else str(depth)))
    cmd=[os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),'-b','--factory-startup','--python-exit-code','1','-P',p,'--',d/'sphere',out,'--indices','0','1','--samples',str(128 if box else 8),'--seeds','3119','4513']
    import tempfile
    with tempfile.TemporaryFile('w+t') as f:
        if subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT).returncode:
            f.seek(0);raise RuntimeError(f.read()[-3000:])
    fs=run.load(d/'sphere/frames.json')
    for event in map(json.loads,(out/'events.jsonl').read_text().splitlines()):
        if 'corner_error' not in event:continue
        f=fs[event['frame']]
        need(event['corner_error']<1e-5 and event['max_offset_error']<1e-6 and np.allclose(event['eye'],f['eye']) and np.allclose(event['tint'][:3],f['tint']),'camera/material transform')
        for (position,color,power),radius,L in zip(event['lights'],event['radii'],f['lights'],strict=True):
            need(np.allclose(L['position'],position) and np.allclose(L['power'],np.asarray(color)*power/(4*np.pi)) and np.isclose(L['radius'],radius),'sphere units')
        log('corners / offsets',event['corner_error'],event['max_offset_error'])
    pics=[]
    for i in (0,1):
        a,b=[np.load(out/f'{i}-{s}.npy',mmap_mode='r') for s in (3119,4513)]
        if box:a,b=a[y:y+240,x:x+240],b[y:y+240,x:x+240]
        pics.append(np.stack([ref.display((a+b)*.5),ref.display(a),ref.display(b)]))
    arr=np.stack(pics)
    np.save(d/(out.name+'.npy'),arr)
    shutil.rmtree(out)
    log('reference',out.name,run.pair_rms((arr[:,1].astype('f4')-arr[:,2])*.5))

def godot(d):
    os.environ.setdefault('GODOT',str(Path.home()/'Library/Caches/Aspect/Godot-4.7.2/Godot.app/Contents/MacOS/Godot'))
    for tier in ('fast','indirect'):
        for action in ('rate','capture'):
            p=d/f'{tier}-{action}'
            subprocess.run([sys.executable,run.W/'third-party/run.py',d/'point',tier,action,p,'--poses','0,1,2,3,4,5,6,7']+(['--save','0,1'] if action=='capture' else []),check=True)

def compare(d,e,masked,extra=None):
    opts='--hard-rays --ordered-landings --emitter-samples 4'+('' if masked else ' --emitter-opaque')
    onward=opts+' --surface-bounce 4 --donor-sky'
    modes=dict(direct=opts+' --bypass',return4=onward,aperture4=onward+' --emitter-aperture')
    if extra:
        onward+=' --camera-owner'
        modes=dict(direct=opts+' --camera-owner --bypass',return4=onward,aperture4=onward+' --emitter-aperture',domain4=onward+' '+extra)
    log('engine',comparison.fingerprint(run.files(e.parent)),'packet',comparison.fingerprint(run.inputs(d/'sphere')))
    if extra:
        from domain_readers import variant
        aimed=variant(e,d/'aimed',True,False)
        modes['aim']=modes['domain4']
    run.MODES.update(modes)
    for i,order in enumerate([list(modes),list(modes)[::-1]]):
        for k in order:
            p=d/('clock'+str(i)+k)
            c={}
            q=run.invoke(aimed if k=='aim' else e,d/'sphere',k,8,0,p,counters=c)
            log('domain compile us',c.get('domain_compile_us'))
            rows=run.read(p/'frames.csv')
            dt=np.diff([float(rows[0]['begin_us'])]+[float(r['done_us']) for r in rows])/1000
            log(k,*[round(q[x],4) for x in ('mean','fps','gpu','update','launch_first','metal','rss')],dt.round(3).tolist(),*[r.splitlines()[0] for r in q['power']])
            shutil.rmtree(p)
    for k in modes:
        run.invoke(aimed if k=='aim' else e,d/'sphere',k,2,0,d/k,[0,1],paths_only=True)
    if extra:
        from domain_readers import audit
        audit(e,d,modes['domain4'])

def stats(d,masked,plate=None):
    records=['fast-capture','indirect-capture','direct','return4','aperture4']
    if (d/'domain4').exists():records+=['domain4','aim']
    y,x=(960,1800) if masked else crop
    box=np.s_[:,y:y+240,x:x+240]
    crops={}
    for k in ('fast','indirect'):
        r=run.load(d/(k+'-rate')/'receipt.json')
        log(k,r['timing']['interval'],r['timing']['hz'],r.get('power_before'),r.get('power_after'),r.get('device_bytes'))
    for name in ('full','crop'):
        a=np.load(d/(name+'.npy'),mmap_mode='r')
        ref=a[:,0].astype('f4')
        log(name,'split',run.pair_rms((a[:,1].astype('f4')-a[:,2])*.5))
        for k in records:
            if not (d/k).exists():continue
            b=np.stack([run.rgb(d/k/f'{j:06d}.png') for j in (0,1)])
            if name=='crop':
                b=b[box].copy();crops[k]=b
            err=b-ref
            log(name,k,'space motion',run.pair_rms(err),'peak',abs(err).max())
        if name=='crop':crops['Cycles']=ref.astype('u1')
    if plate:
        names={'direct':'Return disabled','return4':'Hardware return','aperture4':'Previous aperture',
               'aim':'Readdressed domains','domain4':'Compiled domains','fast-capture':'Godot Fast, point',
               'indirect-capture':'Godot Indirect, point','Cycles':'Cycles'}
        h=Image.new('RGB',(240*len(crops),712),'#151d25')
        f=ImageFont.truetype('/System/Library/Fonts/Supplemental/Arial.ttf',16)
        draw=ImageDraw.Draw(h)
        title='Khronos Sponza' if masked else 'Country Kitchen'
        draw.text((5,8),f'{title}   /   3840 × 2160   /   reduced pose 0 above, native ({x}, {y}) crops at poses 0 and 1 below   /   Cycles 16 paths full, 256 per crop',font=f)
        overview=np.load(d/'full.npy',mmap_mode='r')[0,0]
        for i,(k,a) in enumerate(crops.items()):
            X=240*i
            draw.text((X+5,39),names[k],font=f)
            full=overview if k=='Cycles' else run.rgb(d/k/'000000.png')
            h.paste(Image.fromarray(full).resize((240,135),Image.Resampling.LANCZOS),(X,66))
            draw.rectangle((X+x//16,66+y//16,X+(x+240)//16,66+(y+240)//16),outline='#35ffdd')
            for j in range(2):h.paste(Image.fromarray(a[j]),(X,213+246*j))
        h.save(plate,quality=93)

def registration(d,e):
    run.MODES['direct64']='--hard-rays --camera-owner --ordered-landings --emitter-samples 64 --emitter-opaque --bypass'
    run.invoke(e,d/'sphere','direct64',2,0,d/'direct64',[0,1],paths_only=True)

def orders(d):
    y,x=crop
    refs=[np.load(d/(s+'.npy'))[:,0].astype('f4') for s in ('crop0','crop1','crop')]
    for name in ('direct','direct64','return4','domain4','aim'):
        if not (d/name).exists():continue
        b=np.stack([run.rgb(d/name/f'{j:06d}.png')[y:y+240,x:x+240].copy() for j in (0,1)]).astype('f4')
        log(name,'mean',b.mean(),'errors by depth',[run.pair_rms(b-a) for a in refs])
        if name.startswith('direct'):
            shifts={(dy,dx):float(np.mean((b[:,3+dy:237+dy,3+dx:237+dx]-refs[0][:,3:237,3:237])**2)**.5)
                    for dy in range(-3,4) for dx in range(-3,4)}
            log('registration',min(shifts.items(),key=lambda t:t[1]),'centre',shifts[0,0])
    log('reference means',[float(a.mean()) for a in refs],'changes',[run.pair_rms(b-a) for a,b in zip(refs,refs[1:])])

def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=['kitchen','sponza','visibility'])
    p.add_argument('--plate',type=Path)
    p.add_argument('--extra',help='additional Kitchen emitter switches, including aperture')
    a=p.parse_args()
    masked=a.scene=='sponza'
    if a.extra:need(a.scene=='kitchen' and '--emitter-method 23' in a.extra,'onward audit needs opaque Kitchen and method 23')
    if masked:sp(d)
    else:prepare(d)
    if a.scene=='visibility':
        subprocess.run([os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),'-b','--factory-startup','--python-exit-code','1','-P',here/'domain_visibility.py','--',d/'sphere'],check=True)
        return
    run.build(d/'build')
    godot(d)
    compare(d,d/'build/world',masked,a.extra)
    for b in (None,(960,1800) if masked else crop):cycles(d,b,masked)
    stats(d,masked,a.plate)
    if not masked:
        for depth in (0,1):cycles(d,crop,False,depth)
        registration(d,d/'build/world')
        orders(d)
if __name__=='__main__':sys.exit(scratch.managed(main))
