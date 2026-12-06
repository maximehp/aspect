"""Dynamic direct visibility comparison. Use --help. All scratch is disposable."""
import argparse,json,re,sys,subprocess,tempfile
from pathlib import Path
sys.dont_write_bytecode=True
import compiler as c
from compiler import np,ref,run,need,emit
import scratch

base=run.MODES['legacy']+' --optical-effort 1'
modes={'O1':base,'map':base+' --ordered-landings'}
for s in (0,32,128):
    modes[str(s)]=modes['map']+f' --beam-side {s}'
modes['scalar']=modes['32']+' --beam-scalar'
run.MODES.update(modes)

def timing(exe,room,root,reps):
    samples={k:[] for k in modes}
    for rep in range(reps):
        for k in list(modes)[::1 if rep%2==0 else -1]:
            d=root/f'{k}-{rep}'
            q=run.invoke(exe,room,k,64,0,d)
            rows=run.read(d/'frames.csv')
            dt=np.diff([float(rows[0]['begin_us'])]+[float(r['done_us']) for r in rows])/1000
            samples[k].append((dt,q))
    for k,seq in samples.items():
        intervals=np.concatenate([t for t,q in seq])
        means={key:np.mean([q[key] for t,q in seq]) for key in
               ('gpu','update','encode','after_first','launch_first','metal','rss')}
        run.MODES['split']=modes[k]+' --stages'
        d=root/f'split-{k}'
        q=run.invoke(exe,room,'split',64,0,d)
        rows=run.read(d/'frames.csv')[1:]
        stages=np.array([[float(r[j]) for j in ('gpu_ms','map_gpu_ms','return_gpu_ms')] for r in rows])
        gpu,prep,bounce=stages.mean(axis=0)
        emit('timing',room=room.name,mode=k,mean=intervals.mean(),fps=1000/intervals.mean(),
             p50_95_99_max=np.percentile(intervals,[50,95,99,100]).tolist(),runs=[t.mean() for t,q in seq],
             power=sorted({p.splitlines()[0] for t,r in seq+[(None,q)] for p in r['power']}),
             split=[prep,bounce,gpu],**means)

def audit(exe,room,root,k,n):
    text=subprocess.check_output([exe,'--legacy-packet','--scene',room/'scene.json','--out',root,
                                  *modes[k].split(),'--count',str(n),'--beam-audit'],text=True)
    counts=dict((a,int(b)) for a,b in re.findall(r'\b(beam_bytes|key_bytes|rebuilds|b\d+)=(\d+)',text))
    emit('audit',room=room.name,mode=k,**counts)
    if n==4:need(counts['rebuilds']==3,'reuse identical final and first visibility')
    need(all(counts['b'+str(i)]==0 for i in (4,5,10,11)), 'beam disagrees with segment')
    if '--beam-witness' in modes[k]:
        need(counts['b1']==counts['b7']==0,'single witness cannot certify clearance')
        need(counts['b0']>0 and counts['b2']>0,'exercise both fallback and blockage')
        if n==64:need(counts['rebuilds']==64,'changing positions require a fresh proof')

def images(exe,room,root,refs,plate):
    if refs is None:
        refs=root
        subprocess.run([sys.executable,'-B',ref.HERE/'common.py',room,root,'draw','--spp','16'],
                       check=True,stdout=subprocess.DEVNULL)
    pairs=c.load_refs(refs,room,ref.inputs(room))
    oracle={};control={};worst=0
    for k in modes:
        imgs=run.invoke(exe,room,k,33,0,root/k,c.IDS)
        for i,pair in pairs.items():
            im=np.stack([imgs[i],imgs[i+1]]).astype('i2')
            error=im-pair[0]
            if k=='O1':control[i]=im
            if k=='0':
                oracle[i]=im
                if plate is not None:
                    for frame in range(2):
                        change=im[frame]-control[i][frame]
                        peak,x,y=run.worst(run.tile(change))
                        if peak>worst:
                            worst=peak
                            row=[pair[0][frame],control[i][frame],im[frame],np.clip(128+4*change,0,255)]
                            label=f'{room.name}   frame {i+frame}   native 120 px at ({x}, {y})'
                            best=(label,[a[y:y+120,x:x+120].astype('u1') for a in row])

            diff=im-oracle[i] if i in oracle else None
            emit('image',room=room.name,mode=k,pair=i,rms=run.pair_rms(error),
                 worst=[run.worst(run.tile(e)) for e in [error,error[1]-error[0]]],
                 vs_ray=None if diff is None else run.pair_rms(diff),
                 peak=None if diff is None else int(abs(diff).max()))
            if diff is not None:need(not diff.any(),'image differs from direct rays')
    if plate is not None and worst:plate.append(best)
    for k in ('32','128','scalar'):audit(exe,room,root/f'a{k}',k,64)

def fixture(exe,root,extra=()):
    # A light at the eye would not test shadow order. Use an offset light
    # and move a masked sheet across an opaque strip, including coincident
    # depth, a grazing seam near a cube corner, and a degenerate triangle.
    import struct
    draws=[];v=[];ix=[]
    def sheet(z,l,r,b,t,mat,obj):
        j=len(v)
        v.extend((x,y,z,0,0,-1,0,0) for y in (b,t) for x in (l,r))
        draws.append(dict(first=len(ix),count=6,material=mat,object=obj))
        ix.extend(j+i for i in (0,2,1,2,3,1))
    sheet(4,-5,5,-3,3,0,0)
    sheet(2,-2.2,-.65,-3,3,1,1)
    sheet(2,-.9,-.65,-2,2,0,2)
    sheet(2,-.6499,-.5,-1,1,0,2)
    sheet(1.9,-.8,-.8,-2,2,0,0)
    # Even if the masked sheet wins the coincident nomination, there
    # must be an unambiguous blocker to exercise whole-cell proofs.
    if extra:sheet(2,-.35,.25,-1,1,0,2)
    (root/'vertices.bin').write_bytes(b''.join(struct.pack('<8f',*p) for p in v))
    (root/'indices.bin').write_bytes(struct.pack(f'<{len(ix)}I',*ix))
    materials=[dict(base=[1,1,1,a],roughness=.7,metallic=0,cutoff=cut) for a,cut in [(1,-1),(0,.5)]]
    (root/'scene.json').write_text(json.dumps(dict(materials=materials,draws=draws)))
    frames=[dict(eye=[0,0,0],forward=[0,0,1],right=[1,0,0],up=[0,.5625,0],
                 lights=[dict(position=[-1.55,0,0],power=[36]*3)],tint=[1]*3,ambient=[0]*3,
                 offsets=[[0,0,0],[x,0,0],[y,0,0]]) for x,y in [(0,0),(.1,.5),(0,0)]]
    (root/'frames.json').write_text(json.dumps(frames+[dict(frames[2],tint=[.7,.8,.9])]))
    for k in ('0','32','128',*extra):
        ims=run.invoke(exe,root,k,3,0,root/k,[0,1,2])
        if k=='0':control=ims
        else:
            need(all(np.array_equal(ims[j],control[j]) for j in control),'fixture image')
            audit(exe,root,root/f'a{k}',k,4)
        need(np.array_equal(ims[0],ims[2]) and not np.array_equal(ims[0],ims[1]),'motion')

def witnesses(exe,root,reps,town_timing_only=False):
    # Keep ownership and downstream lighting fixed for all hard-shadow
    # comparisons. Collapse expensive construction to one ray per cell.
    extra=('w32','w128')
    modes.pop('scalar')
    for k in extra:modes[k]=modes[k[1:]]+' --beam-witness'
    run.MODES.update(modes)
    if not town_timing_only:
        d=root/'fixture';d.mkdir()
        fixture(exe,d,extra)
    for name in (('town_view',) if town_timing_only else (*c.ROOMS,'town_view')):
        room=(ref.W/'assets'/name).resolve()
        h=ref.inputs(room)
        emit('input',room=name,digest=c.comparison.fingerprint(h),changes=run.changes(room,64))
        d=root/name;d.mkdir()
        timing(exe,room,d,reps)
        if town_timing_only:
            need(h==ref.inputs(room),'changed inputs')
            continue
        control=run.invoke(exe,room,'0',33,0,d/'oracle',c.IDS)
        if name=='town_view':
            run.MODES['previousHard']=base+' --beam-side 0'
            old=run.invoke(exe,room,'previousHard',33,0,d/'previous',c.IDS)
            emit('town_order_delta',peak=max(int(abs(control[j].astype('i2')-old[j]).max()) for j in c.IDS))
            del old
        audit(exe,room,d/'a128','128',64)
        for k in extra:
            audit(exe,room,d/f'a{k}',k,64)
            ims=run.invoke(exe,room,k,33,0,d/f'i{k}',c.IDS)
            need(all(np.array_equal(ims[j],control[j]) for j in c.IDS),'witness vs ordered ray')
        emit('equal',room=name,poses=c.IDS)
        need(h==ref.inputs(room),'changed inputs')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['check','time','images','witness','witness-town-time'])
    p.add_argument('--build',type=Path,help='reuse an isolated run.build directory')
    p.add_argument('--plate',type=Path,help='optional new PNG with adverse inspection patches')
    p.add_argument('--refs',type=Path,help='reuse verified Cycles draws')
    p.add_argument('--repeats',type=int,default=4)
    p.add_argument('--rooms',nargs='+',choices=c.ROOMS,default=c.ROOMS)
    a=p.parse_args()
    if a.repeats<2 or a.repeats%2:p.error('use even repeats >=2')
    def work(root):
        build=a.build or root/'build'
        if not a.build:run.build(build)
        frozen=ref.load(build/'freeze.json')
        exe=build/'world'
        need(frozen==dict(source=run.files(build),binary=ref.sha(exe)),'changed build')
        emit('engine',digest=c.comparison.fingerprint(frozen['source']))
        if a.action=='check':return fixture(exe,root)
        if a.action in ('witness','witness-town-time'):
            return witnesses(exe,root,a.repeats,a.action=='witness-town-time')
        plate=[] if a.plate else None
        for name in a.rooms:
            room=(ref.W/'assets'/name).resolve()
            h=ref.inputs(room)
            d=root/name;d.mkdir()
            if a.action=='time':timing(exe,room,d,a.repeats)
            else:images(exe,room,d,a.refs,plate)
            need(h==ref.inputs(room),'changed inputs')
        if plate:
            from PIL import Image,ImageDraw
            out=Image.new('RGB',(1020,40+286*len(plate)),(25,28,32))
            draw=ImageDraw.Draw(out)
            for j,t in enumerate(['Cycles · 32 spp','World O1','Hard visibility · beams','4x difference vs O1 + 128']):
                draw.text((12+252*j,10),t)
            for i,(label,row) in enumerate(plate):
                y=40+286*i
                draw.text((12,y),label.replace('first','Grey & White').replace('second','Kitchen'))
                for j,r in enumerate(row):
                    out.paste(Image.fromarray(r).resize((240,240),0),(12+252*j,y+25))
            with a.plate.open('xb') as f:out.save(f,format='PNG')
    return scratch.managed(work)

if __name__=='__main__':sys.exit(main())
