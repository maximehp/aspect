"""Native paired-interface comparison on the public Khronos Vase packet."""
import argparse, re, subprocess
from glass_path import (Path,sys,json,run,ref,np,need,comparison,routes,glass,fixture,Image,ImageDraw,scratch)
from hard import common

for k,s in dict(plain='--glass-plain',single='--glass-family 1',fan='--glass-family 4').items():
    run.MODES[k]=routes[k]=routes['eight']+' '+s

for k,s in dict(vector='--glass-packed',fallback='--glass-invalidate',ordered='--ordered-landings').items():
    options=routes['fan']
    if k=='ordered':options=options.replace('--ceiling-landings','')
    run.MODES[k]=routes[k]=options+' '+s
run.MODES['escape']=routes['escape']=routes['eight']+' --glass-escape'
run.MODES['both']=routes['both']=routes['fan']+' --glass-escape'
run.MODES['bothOrdered']=routes['bothOrdered']=routes['ordered']+' --glass-escape'
run.MODES['nativeRaw']=routes['nativeRaw']='--hard-rays --hardware-landings --glass-interfaces 8'
run.MODES['native8']=routes['native8']='--hard-rays --hardware-landings --glass-interfaces 8 --glass-plain'

for k,opts in dict(nativePair='--glass-family 4',nativeEscape='--glass-escape',
                   nativeBoth='--glass-family 4 --glass-escape').items():
    run.MODES[k]=routes[k]=routes['native8']+' '+opts

def check(exe,t):
    # Merge adjacent glass draws in the existing air-separated and TIR
    # fixtures. Move the camera off the triangulation seam.
    for tir in (False,True):
        d=t/('tir' if tir else 'plates')
        fixture(exe,d,tir)
        p=d/'scene.json';scene=run.load(p);draws=scene['draws']
        draws[0]['count']=draws[-1]['first']
        scene['draws']=[draws[0],draws[-1]]
        p.write_text(json.dumps(scene))
        p=d/'frames.json';poses=run.load(p);poses[0]['eye'][0]=.04
        p.write_text(json.dumps(poses))
        run.MODES['fixture']=routes['fan']+' --camera-owner'
        a,b=[run.invoke(exe,d,k,1,0,t/(d.name+k),[0])[0][1080,1920] for k in ('eight','fixture')]
        expect=ref.display(.4*(.96*np.array([.8,1,1]))**(2 if tir else 4)).astype(float)
        need(max(abs(a-expect).max(),abs(b-expect).max())<=1,'paired fixture mismatch')
        print(d.name,a,b,expect,flush=True)

def timing(exe,d,t,keys,rounds,do_split):
    for j in range(rounds):
        for k in keys[::1 if j%2==0 else -1]:
            q=t/f'{j}-{k}'
            if do_split:
                cov=[]
                stage=common.split(exe,d,d/'frames.json',k,64,q,cov)
                need(len(cov)==64,'coverage missing')
                print('SPLIT',j,k,stage,'coverage',np.mean(cov[1:]),flush=True)
            else:
                a=run.invoke(exe,d,k,64,0,q)
                rows=run.read(q/'frames.csv')
                dt=np.diff([float(rows[0]['begin_us'])]+[float(v['done_us']) for v in rows])/1000
                print('FRAME',j,k,*[v.splitlines()[0] for v in a['power']],
                      *[round(a[f],5) for f in ('mean','fps','gpu','update','launch_first','metal','rss')],
                      np.percentile(dt,[95,99],method='higher'),flush=True)

def count(exe,d,t,k):
    flags=routes[k].split()+['--glass-count']
    log=subprocess.check_output([exe,'--scene',d/'scene.json','--out',t/k,
        '--count','64',*flags],text=True)
    run.verify_profile(flags,log,run.load(d/'scene.json'))
    vals=np.asarray([list(map(int,s.split()[1:])) for s in log.splitlines() if s.startswith('glass_counts ')])
    need(len(vals)==64 and np.array_equal(vals[:,0],np.arange(64)),'missing coverage')
    print(k,re.findall('glass_cone_faces=.*',log),re.search('glass_family_us=.*',log)[0],'counts',vals[:,[1,2,3,4,5,8,9,10]].sum(0),
          'max errors',vals[:,6:8].max(0).astype('u4').view('f4'),
          'fraction per frame',np.percentile(vals[:,3:5].sum(1)/vals[:,2],[0,50,100]),flush=True)

def compare(exe,d,t,keys,plate,spp):
    t.mkdir()
    files={(i,k):run.invoke(exe,d,k,2,i,t/f'{k}{i}',[i,i+1],paths_only=True)
           for i in (0,31) for k in keys}
    for i in (0,31):
        again=run.invoke(exe,d,'native8',2,i,t/f'repeat{i}',[i,i+1])
        for j,b in again.items():
            delta=b.astype('i2')-run.rgb(files[i,'native8'][j])
            print('NATIVE_REPEAT',j,np.any(delta,axis=2).sum(),abs(delta).max(),flush=True)
    print('GPU capture complete',flush=True)
    for i in (0,31):
        v={k:np.stack([run.rgb(p) for p in files[i,k].values()]).astype('i2') for k in keys}
        for k,b in v.items():
            e=b-v['eight']
            m=abs(e).max(axis=3)
            print('DELTA',i,k,run.pair_rms(e),[int((m>j).sum()) for j in (0,8,64)],m.max(),
                  np.unravel_index(m.argmax(),m.shape),flush=True)
        for k in ('nativePair','nativeEscape','nativeBoth','nativeRaw'):
            e=v[k]-v['native8']
            print('NATIVE_DELTA',i,k,run.pair_rms(e),np.any(e,axis=3).sum(),abs(e).max(),flush=True)
        cache=t/f'{i}.npy'
        ref.prepare(d,i,cache,spp=spp,packet_basis=True)
        a,x,y=np.load(cache).astype('i2')
        for k,b in {**v,'split':a+(x-y)*.5}.items():
            e=b-a
            print('ERROR',i,k,run.pair_rms(e),run.pair_rms(e[:,900:1260,1680:2160]),
                  run.tile(e).max(),run.tile(e[1]-e[0]).max(),flush=True)
        for k in ('fan','vector','both','native8'):
            m=abs(v[k]-v['eight']).max(axis=3)
            j,y0,x0=np.unravel_index(m.argmax(),m.shape)
            print('PEAK',i,k,(j,y0,x0),*[z[j,y0,x0].tolist() for z in (v['eight'],v[k],a,x,y)],flush=True)
        del a,x,y,v
    if plate:detail(t,plate,spp)

def detail(t,plate,spp):
    from PIL import ImageFont
    font=ImageFont.load_default(size=17)
    out=Image.new('RGB',(1600,960),'#101419')
    draw=ImageDraw.Draw(out)
    columns=[('eight','Ordered hardware'),('fan','Four paired exits'),
             ('native8','Native nearest, mixed opacity'),('ref',f'Cycles, {2*spp} paths')]
    for j,(_,name) in enumerate(columns):
        draw.text((400*j+12,10),name,font=font,fill='white')
    for row,(i,x,y,zoom) in enumerate(((0,1920,1080,1),(31,1778,2067,20),(32,1875,2097,20))):
        top=42+row*304
        draw.text((12,top),f'Pose {i}    /    {zoom}x native pixels    /    center ({x}, {y})',font=font,fill='#acc9dc')
        for j,(k,_) in enumerate(columns):
            start=i if i==0 else 31
            if k=='ref':im=Image.fromarray(np.load(t/f'{start}.npy',mmap_mode='r')[0,i-start])
            else:im=Image.open(t/f'{k}{start}'/f'{i:06d}.png').convert('RGB')
            w,h=200//zoom,120//zoom
            crop=im.crop((x-w,y-h,x+w,y+h))
            out.paste(crop.resize((400,240),Image.Resampling.NEAREST),(400*j,top+28))
            if zoom>1:
                draw.rectangle((400*j+199,top+147,400*j+220,top+168),outline='#62ecfd')
                draw.text((400*j+12,top+272),str(im.getpixel((x,y))),font=font,fill='white')
    out.save(plate,quality=95,subsampling=0)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--actions',nargs='+',choices=['check','time','split','count','physical'],
                   default=['check','time','split','count','physical'])
    p.add_argument('--rounds',type=int,default=3)
    p.add_argument('--plate',type=Path)
    p.add_argument('--spp',type=int,default=8)
    args=p.parse_args()
    def work(t):
        run.build(t/'build')
        exe=t/'build/world';d=glass(t)
        need(np.isfinite(np.fromfile(d/'vertices.bin',dtype='<f4')).all(),'nonfinite vertices')
        print('source',comparison.fingerprint(run.files(exe.parent)),'packet',comparison.fingerprint(ref.inputs(d)),flush=True)
        keys=['eight','plain','single','fan','vector','fallback','escape','both','native8','nativePair','nativeEscape','nativeBoth','nativeRaw']
        if 'check' in args.actions:check(exe,t)
        if 'time' in args.actions:timing(exe,d,t,keys,args.rounds,False)
        if 'split' in args.actions:
            isolated=[]
            for k in keys:
                run.MODES[k+'Only']=routes[k]+' --glass-only'
                isolated.append(k+'Only')
            q=t/'stages';q.mkdir()
            timing(exe,d,q,keys+isolated,args.rounds,True)
        if 'count' in args.actions:
            q=t/'count';q.mkdir()
            for k in ('single','fan','vector','ordered','escape','both','bothOrdered','nativeBoth'):count(exe,d,q,k)
        if 'physical' in args.actions:compare(exe,d,t/'physical',keys+['full','ordered'],args.plate,args.spp)
    return scratch.managed(work)
if __name__=='__main__':sys.exit(main())
