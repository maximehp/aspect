"""Native direct-only Truck Town performance and error sweeps, disposable by default."""
import sys
sys.dont_write_bytecode=True
from finite import (np,run,prepare,source,log,need,Path,re,json,common,subprocess,
                    scratch,Image,ImageDraw,ImageFont,comparison,shutil,argparse,os)
import csv,io,finite,source_history

# Include a cut, independent movement and nonadjacent views. Captures and
# timing traverse the same selected states. Temporal history starts empty.
states=(*range(8),*range(25,33),*range(48,56))
pairs=((0,1),(31,32))
crop=np.s_[1200:1440,960:1200]
labels={'S':'Spiral','Q':'Randomized','A':'Adaptive','B':'Early stop','T':'Temporal',
        'P':'Aperture','H':'Residual','X':'Uniform residual','E':'Edge residual','C':'Combined','V':'Radial','D':'Radial edges',
        'J':'Coherent adaptive','K':'Coherent radial','L':'Radial aperture','G':'Coherent aperture',
        'F':'Growing minimum'}
colours=dict(zip(labels,('#00a6a0','#7084c4','#d5a448','#ac8cd8','#39b9ee','#da6f38',
                         '#f0437c','#c7cdcf','#77cd61','#efbcac','#f6d780','#d895ff','#b9dcf5','#ffff83','#a9db45','#f2ad55')))
colours['F']='#ffeb93'
methods=dict(S=0,Q=1,A=2,B=3,T=1,P=0,H=12,X=10,E=11,C=13,V=14,D=15,J=2,K=14,L=16,G=16,F=2)
def options(f,n,seed=37):
    return ('--hard-rays --ordered-landings --bypass --camera-owner --emitter-opaque'
            f' --emitter-samples {n}'+(' --emitter-aperture' if f in 'PCLG' else '')+
            (' --emitter-coherent' if f in 'JKGF' else '')+
            (f' --emitter-method {methods[f]} --emitter-seed {seed}' if methods[f] else ''))

def set_mode(k):
    f,n=k[0],int(k[1:])
    run.MODES[k]=options(f,n)

def exe(d,k):
    return d/('history' if k.startswith('T') else 'growing' if k.startswith('F') else 'engine')/'world'

def setup(d,temporal):
    prepare(d)
    fs=run.load(d/'sphere/frames.json')
    (d/'track.json').write_text(json.dumps([fs[i] for i in states]))
    run.build(d/'engine')
    log('engine',comparison.fingerprint(run.files(d/'engine')),'public input',comparison.fingerprint(run.inputs(source)))
    shutil.copytree(d/'engine',d/'growing')
    p=d/'growing/source_controls.metal'
    s=p.read_text()
    mark='if(flat)count=min(4u,max(1u,count/16u));'
    need(s.count(mark)==1,'adaptive benchmark anchor')
    p.write_text(s.replace(mark,'if(flat)count=(count+7u)/8u;'))
    log('growing',comparison.fingerprint(run.files(d/'growing')))
    if temporal:
        shutil.copytree(d/'engine',d/'history')
        source_history.install(d/'history')
        log('temporal',comparison.fingerprint(run.files(d/'history')))

def timing(d,modes,require=None):
    stats={k:[] for k in modes}
    for r,seq in enumerate((modes,modes[::-1])):
        for k in seq:
            path=d/f't{r}{k}'
            q=run.invoke(exe(d,k),d/'sphere',k,len(states),0,path,frames=d/'track.json')
            rows=run.read(path/'frames.csv')
            dt=np.diff([float(rows[0]['begin_us'])]+[float(z['done_us']) for z in rows])/1000
            need(abs(dt.mean()-q['mean'])<1e-5,'interval')
            log('pass',r,k,round(q['mean'],3),q['device'],[s.splitlines()[0] for s in q['power']])
            if require:need(all(require in s.splitlines()[0] for s in q['power']),'power changed')
            stats[k].append((dt,[q[j] for j in ('gpu','update','launch_first','metal','rss')]))
    out={};clocks={}
    for k,rows in stats.items():
        dt=np.concatenate([z[0] for z in rows])
        a=np.array([z[1] for z in rows])
        out[k]=float(dt.mean())
        clocks[k]=[out[k],1000/out[k],*np.percentile(dt,[50,95,99]),
                   *(z[0].mean() for z in rows),*a[:,:3].mean(0),*(a[:,3:].max(0)/1e6)]
        log('clock',k,*np.round(clocks[k],3))
    return out,clocks

def history(d):
    # CPU counting on a separate run, after completion. The active stamp
    # excludes stale pixels in either ping-pong buffer.
    cmd=[exe(d,'T16'),*options('T',16).split(),'--scene',d/'sphere/scene.json','--out',d/'audit',
         '--frames',d/'track.json','--count',str(len(states))]
    s=subprocess.check_output(cmd,env=dict(os.environ,ASPECT_HISTORY_CHECK='1'),text=True)
    a=np.array(re.findall(r'^history (\d+) (\d+) (\d+) (\d+)$',s,re.M),dtype=np.int64)
    need(len(a)==len(states) and a[0,3]==0 and a[1,3]>0 and a[states.index(32),3]==0,f'history rejection {a} {s[-1500:]}')
    log('history resets',[states[i-1] for i,j,_,_ in a if i==j],'visible and reused',a[:,2:].sum(0),
        'per-state share',np.round(a[:,3]/a[:,2],4))

def capture(d,k,poses):
    path=d/('capture'+k)
    keep=[states.index(i) for i in poses]
    # Stateful replay includes all earlier frames, fresh renders need only
    # requested poses. Reordering this way is valid on this stateless route.
    if k.startswith('T'):
        fs=d/'track.json';n=max(keep)+1
    else:
        fs=d/'selected.json'
        track=run.load(d/'track.json')
        fs.write_text(json.dumps([track[i] for i in keep]))
        n=len(poses);keep=list(range(n))
    files=run.invoke(exe(d,k),d/'sphere',k,n,0,path,keep,frames=fs,paths_only=True)
    return {i:files[j] for i,j in zip(poses,keep)}

def dense(d,poses):
    # Eight 256-site draws. Save only aggregate display planes after
    # adding linear RGB. This build is deliberately excluded from timings.
    # Empty primary pixels are zero because the packet has black ambient.
    root=d/'dense'
    shutil.copytree(d/'engine',root)
    def edit(ext,old,new,last=False):
        p=root/('world.'+ext)
        s=p.read_text()
        need(old in s and (last or s.count(old)==1),'dense anchor '+old)
        i=s.rindex(old)
        p.write_text(s[:i]+new+s[i+len(old):])
    edit('metal','fragment float4 shade(GradIn h [[stage_in]],',
         'fragment float4 shade(GradIn h [[stage_in]], device packed_float3 *curveLinear [[buffer(20)]],')
    mark='    float3 x=pow(1.65f*max(L,0.0f),float3(1.24f));'
    edit('metal',mark,'    curveLinear[uint(h.clip.x)+3840*uint(h.clip.y)]=packed_float3(L);\n'+mark,True)
    source_history.specialized(root,'    curveLinear[uint(h.clip.x)+3840*uint(h.clip.y)]=packed_float3(L);')
    edit('mm','    Texture owners;','    Texture owners; id<MTLBuffer> linear;')
    mark='        if(resolve)[enc setFragmentTexture:owners atIndex:12];'
    edit('mm',mark,mark+"""
        if(resolve){
            if(!linear)linear=[dev newBufferWithLength:12ull*W*H options:MTLResourceStorageModeShared];
            check(linear!=nil,@"linear buffer");
            memset(linear.contents,0,linear.length);
            [enc setFragmentBuffer:linear offset:0 atIndex:20];
        }""")
    mark='        engine.beams.collect();'
    edit('mm',mark,mark+"""
        NSString *path=join(out,[NSString stringWithFormat:@"%d.rgb",index]);
        FILE *file=fopen(path.fileSystemRepresentation,"wx");
        check(file&&fwrite(engine.linear.contents,1,engine.linear.length,file)==engine.linear.length&&!fclose(file),@"linear store");""")
    subprocess.run(['sh',root/'build.sh'],check=True)
    fs=run.load(d/'sphere/frames.json')
    path=d/'dense.json';path.write_text(json.dumps([fs[i] for i in poses]))
    sums=[{i:np.zeros((2160,3840,3),'f4') for i in poses} for _ in range(2)]
    seeds=(57829,91783,1301,3847,9581,211,48841,887)
    if len(poses)==2:seeds=seeds[:2]
    for k,seed in enumerate(seeds):
        run.MODES['dense']=options('Q',256,seed)
        out=d/f'r{seed}'
        run.invoke(root/'world',d/'sphere','dense',len(poses),0,out,frames=path)
        for j,i in enumerate(poses):
            raw=out/f'{j}.rgb'
            sums[k%2][i]+=np.fromfile(raw,'<f4').reshape(2160,3840,3)
            raw.unlink()
        log('dense draw',k+1)
    data=[{}, {}, {}]
    for i in poses:
        a,b=[q.pop(i)*(2/len(seeds)) for q in sums]
        for j,L in enumerate((a,b,(a+b)*.5)):
            p=d/f'dense-{j}-{i}.png'
            Image.fromarray(common.ref.display(L)).save(p,compress_level=1)
            data[j][i]=p
    return data

def image(path):
    return run.rgb(io.BytesIO(path) if isinstance(path,bytes) else path).astype('f4')

def score(a,b):
    # Native display RGB error and signed frame-change error. Include
    # worst non-overlapping 120-square tile for each, including cuts.
    def loss(x):
        y=np.square(x,dtype='f4')
        q=y.reshape(-1,18,120,32,120,3).mean((0,2,4,5),dtype='f8')
        return [q.mean()**.5,q.max()**.5]
    return [*loss(np.stack((a,b))),*loss(b-a)]

def pair(a,b):
    rms=lambda v:np.square(v,dtype='f4').mean(dtype='f8')**.5
    return [rms(np.stack((a,b))),rms(b-a)]

def structural(x,y):
    # Supplementary disjoint 8x8 display-luma SSIM diagnostic on the
    # moving shadow. Report mean loss and the 99th percentile.
    def blocks(a):
        l=a@np.array([.2126,.7152,.0722])
        return l.reshape(-1,30,8,30,8).transpose(0,1,3,2,4).reshape(-1,64)
    a,b=blocks(x),blocks(y)
    ma,mb=a.mean(1),b.mean(1)
    covariance=((a-ma[:,None])*(b-mb[:,None])).mean(1)
    err=1-(2*ma*mb+2.55**2)/(ma**2+mb**2+2.55**2)*(2*covariance+7.65**2)/(a.var(1)+b.var(1)+7.65**2)
    return err.mean(),np.percentile(err,99)

def refs(d):
    saved=finite.ids
    try:
        finite.ids=tuple(i for p in pairs for i in p)
        independent=finite.cycles(d)
        narrow=finite.cycles(d,(960,1200))
        # Also exercise a warm, uncut temporal sequence in the same crop.
        finite.ids=(5,6)
        narrow.update(finite.cycles(d,(960,1200)))
        return independent,narrow
    finally:finite.ids=saved

def report(d,modes,visual):
    poses=tuple(i for p in pairs+((5,6),) for i in p)
    # Use transient compressed memory while references are running. Keep
    # at most one candidate capture directory on disk, even in broad sweeps.
    store={}
    for k in modes:
        files=capture(d,k,poses)
        store[k]={i:p.read_bytes() for i,p in files.items()}
        for p in files.values():p.unlink()
        log('captured',k)
    log('captures complete')
    dense_a,dense_b,combined=dense(d,poses)
    log('dense complete')
    independent,narrow=refs(d)
    log('references complete, CPU scoring')
    rows={k:[[],[]] for k in ['split',*modes]}
    for i,j in pairs:
        a,b=[np.stack([image(paths[t]) for t in (i,j)]) for paths in (dense_a,dense_b)]
        q=np.stack([image(combined[t]) for t in (i,j)])
        ref=np.stack([independent[t][0] for t in (i,j)]).astype('f4')
        split=np.stack([(independent[t][1].astype('f4')-independent[t][2])*.5 for t in (i,j)])
        rows['split'][0]+=score(*((a-b)*.5))
        rows['split'][1]+=score(*split)
        del a,b,split
        for k in modes:
            img=np.stack([image(store[k][t]) for t in (i,j)])
            rows[k][0]+=score(*(img-q))
            rows[k][1]+=score(*(img-ref))
            if i==31:log('edge',k,img[0,1242,1668],q[0,1242,1668],ref[0,1242,1668])
    for i,j in (pairs[0],(5,6)):
        a,b=[np.stack([image(paths[t])[crop] for t in (i,j)]) for paths in (dense_a,dense_b)]
        q=np.stack([image(combined[t])[crop] for t in (i,j)])
        ref=np.stack([narrow[t][0] for t in (i,j)]).astype('f4')
        split=np.stack([(narrow[t][1].astype('f4')-narrow[t][2])*.5 for t in (i,j)])
        rows['split'][0]+=pair(*((a-b)*.5))
        rows['split'][1]+=pair(*split)
        for k in modes:
            img=np.stack([image(store[k][t])[crop] for t in (i,j)])
            rows[k][0]+=pair(*(img-q))
            rows[k][1]+=pair(*(img-ref))
            split_scores=[pair(*(img-np.stack([narrow[t][h] for t in (i,j)]))) for h in (1,2)]
            log('crop',i,k,'SSIM loss mean p99',*np.round(structural(img,ref),6),
                'peak spatial / motion',abs(img-ref).max(),abs(np.diff(img-ref,axis=0)).max(),
                'independent split spatial motion',*np.round(np.ravel(split_scores),4))
    for k,(a,b) in rows.items():
        log('error',k,'World',*np.round(a,4),'Cycles',*np.round(b,4))
    if 'T16' in modes and 'Q16' in modes:
        for i in (0,1,5,6,31,32):
            err=image(store['T16'][i])-image(store['Q16'][i])
            log('history vs fresh',i,np.max(abs(err)),np.sqrt(np.mean(err**2)),np.count_nonzero(abs(err).max(-1)>32))
    if visual:plate(store,narrow,visual)
    return rows

def compare(times,rows):
    # Compare all measured routes, no interpolation or extrapolation. Each
    # vector contains spatial, signed motion, worst tile and local errors.
    controls=[k for k in times if k[0] in 'SQABTJF']
    for k in times:
        for j,name in enumerate(('World','Cycles','both')):
            def losses(b):
                return np.asarray(rows[b][j] if j<2 else rows[b]).ravel()
            limit=losses(k)
            c=min((a for a in controls if np.all(losses(a)<=limit)),key=times.get,default=None)
            log('eligible',name,k,c,round(times[c]/times[k],3) if c else '-')
    groups=(controls,[k for k in times if k.startswith('P')],[k for k in times if k[0] in 'HXECVDKLG'])
    for ms in (16,32,64,128,160,192,256,512,800,1024):
        for group in groups:
            candidates=[k for k in group if times[k]<=ms]
            if candidates:
                log('budget',ms,group[0],*[min(candidates,key=lambda k:rows[k][j][i])
                                            for j,i in ((0,0),(1,0),(1,-1))])
    # A transfer target should beat competitive routes on all errors.
    # Also report fastest measured member at predeclared nested absolute
    # *model* thresholds. The rest of the report keeps physical error separate.
    for s in (6,4,3,2,1.5,1,.75,.5,.35,.25,.125):
        limit=s*np.array([1,6,1.5,8]*2+[3,4]*2)
        def best(group):
            return min((k for k in group if np.all(np.array(rows[k][0])<=limit)),key=times.get,default=None)
        log('tier',s,*[best(group) for group in groups])
    # Chosen after this development sweep. Confirm separately on fresh data.
    for full,crop,motion in ((7,8,10),(6.8,6,8)):
        limit=np.array([full,40,10,50]*2+[crop,motion]*2)
        log('exploratory Cycles tier',full,crop,motion,*[
            min((k for k in group if np.all(np.array(rows[k][1])<=limit)),key=times.get,default=None)
            for group in groups])

def font(n):
    return ImageFont.truetype('/System/Library/Fonts/Supplemental/Arial.ttf',n)
def plate(store,narrow,path):
    names=[k for k in ('S16','A16','T16','F64','V16','L16') if k in store]+['Cycles']
    w=248*len(names)+16
    im=Image.new('RGB',(w,622),'#161d24')
    d=ImageDraw.Draw(im)
    d.text((12,10),'Truck Town    /    native 4K moving shadow    /    normal exposure    /    frames 5 and 6',font=font(21))
    for i,k in enumerate(names):
        x=12+248*i
        title='Cycles 512' if k=='Cycles' else labels[k[0]]+' '+k[1:]
        d.text((x,52),title,font=font(19))
        for j in (5,6):
            a=narrow[j][0] if k=='Cycles' else image(store[k][j])[crop]
            im.paste(Image.fromarray(a.astype('u1')),(x,82+248*(j-5)))
    d.text((12,588),'Nominal direction budgets differ from actual adaptive and residual work. Temporal uses four-frame history weighting.',font=font(17))
    im.save(path,quality=94,subsampling=0)

def chart(times,rows,path):
    im=Image.new('RGB',(1520,824),'#161d24');d=ImageDraw.Draw(im)
    d.text((45,20),'Truck Town    /    native 4K spherical lights    /    M5 Pro    /    lower left is better',font=font(29))
    d.text((45,68),'Complete dynamic frame time in ms, logarithmic scale. Each point is measured. Selected families. The interactive viewer includes every configuration.',font=font(20))
    for pane,title in enumerate(('World convergence, full spatial RMS, poses 0 and 1',
                                 'Cycles 512, moving shadow change RMS, poses 5 and 6')):
        x=90+pane*745
        d.text((x,122),title,font=font(21))
        loss={k:rows[k][pane][0 if not pane else -1] for k in times}
        lo,hi=(.1,20.) if not pane else (0,5*np.ceil(max(loss.values())/5))
        def px(t):return x+610*np.log(t/6)/np.log(1000/6)
        def py(v):return 622-447*((v-lo)/(hi-lo) if pane else np.log(v/lo)/np.log(hi/lo))
        for t in (10,20,50,100,200,500,1000):
            d.line((px(t),175,px(t),622),'#384149')
            d.text((px(t),634),str(t),anchor='mt',font=font(16))
        for v in (np.linspace(lo,hi,6) if pane else (.1,.2,.5,1,2,5,10,20)):
            d.line((x,py(v),x+610,py(v)),'#384149')
            d.text((x-10,py(v)),f'{v:g}',anchor='rm',font=font(16))
        for family in labels:
            if family not in 'SAJFTPVLD':continue
            pts=sorted((px(times[k]),py(loss[k])) for k in times if k.startswith(family))
            if len(pts)>1:d.line(pts,colours[family],3)
            for u,v in pts:d.ellipse((u-5,v-5,u+5,v+5),colours[family])
    for i,f in enumerate(f for f in labels if f in 'SAJFTPVLD' and any(k.startswith(f) for k in times)):
        x=55+290*(i%5);y=698+36*(i//5)
        d.rectangle((x,y+5,x+18,y+18),fill=colours[f]);d.text((x+28,y),labels[f],font=font(19))
    d.text((45,787),'Display RGB codes. World uses 2048 randomized directions accumulated in linear light. Cycles uses independent light transport.',font=font(17))
    im.save(path)

def table(path,clocks,rows):
    headers='mode mean_ms fps p50_ms p95_ms p99_ms run1_ms run2_ms GPU_ms update_ms first_ms Metal_MB RSS_MB'.split()
    errors='full0 tile0 motion0 motionTile0 full31 tile31 motion31 motionTile31 crop0 cropMotion0 crop5 cropMotion5'.split()
    with path.open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(headers+[prefix+s for prefix in ('world_','cycles_') for s in errors])
        for k,(a,b) in rows.items():
            w.writerow([k,*[round(v,5) for v in clocks.get(k,[])],*(['']*12 if k=='split' else []),
                        *[round(v,6) for v in a+b]])

def read_table(path):
    clocks={};rows={}
    with path.open() as f:
        r=csv.reader(f)
        need(next(r)[13]=='world_full0','unexpected table')
        for row in r:
            k=row[0]
            if k!='split':clocks[k]=list(map(float,row[1:13]))
            rows[k]=[list(map(float,row[13:25])),list(map(float,row[25:37]))]
    return clocks,rows

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('actions',nargs='+',choices=['smoke','time','images','retime','review'])
    p.add_argument('--modes',default='S4 S12 S16 S64 S256 Q16 Q64 Q256 A16 A64 A256 B16 B64 B256 T4 T16 T64 P16 P64 P256 X16 X64 X256 E64 H64 C16 C64 C256 V16 V64 V256 D16 D64 D256 J16 J64 J256 K16 K64 K256 L16 L64 L256 G64 F64 F256')
    p.add_argument('--plate',type=Path)
    p.add_argument('--chart',type=Path)
    p.add_argument('--table',type=Path)
    p.add_argument('--power',help='require this token in each timing power endpoint')
    a=p.parse_args()
    need('smoke' not in a.actions or len(a.actions)==1,'run smoke separately')
    modes=a.modes.split()
    if 'retime' in a.actions or 'review' in a.actions:
        need(len(a.actions)==1 and a.table,'select only retime or review and supply --table')
        clocks,rows=read_table(a.table)
        if 'retime' in a.actions:
            need(set(modes)<=clocks.keys(),'retime needs existing rows from the same build and workload')
            for k in modes:set_mode(k)
            setup(d,any(k.startswith('T') for k in modes))
            _,new=timing(d,modes,a.power)
            clocks.update(new)
            table(a.table,clocks,rows)
        times={k:v[0] for k,v in clocks.items()}
        compare(times,rows)
        if a.chart:chart(times,rows,a.chart)
        return
    temporal='smoke' in a.actions or any(k.startswith('T') for k in modes)
    for k in modes:set_mode(k)
    setup(d,temporal)
    if 'smoke' in a.actions:
        history(d)
        for k in ('L16','G64','S4','Q16','A16','B16','F64','T16','C16'):
            set_mode(k)
            im=image(capture(d,k,(0,1))[0])
            need(im.shape==(2160,3840,3) and im.max()>im.min(),'capture')
            log(k,im.mean(),im.std())
        # Exercise the independent-shift readback build on two states before timing.
        dense(d,(0,1))
    if 'time' in a.actions:times,clocks=timing(d,modes,a.power)
    if 'images' in a.actions:
        if temporal:history(d)
        rows=report(d,modes,a.plate)
        if 'time' in a.actions:
            compare(times,rows)
            if a.table:table(a.table,clocks,rows)
            if a.chart:chart(times,rows,a.chart)
if __name__=='__main__':sys.exit(scratch.managed(main))
