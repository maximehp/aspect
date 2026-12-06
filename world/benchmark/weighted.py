"""Native, full-frame weighted incident comparison. Run from checkout root."""
from pathlib import Path
import argparse,os,re,subprocess,sys,tempfile
sys.dont_write_bytecode=True
import compiler as c
from compiler import run,ref,np,need,emit

def modes():
    base=run.MODES['legacy']+' --optical-effort 1'
    ordered=base+' --ordered-landings'
    run.MODES.update({'O1@0':base,'ordered':ordered})
    names=['legacy','O1@0','ordered']
    for k in ('flat','cell','jump','sparse','dense'):
        run.MODES[k]=ordered+' --weighted '+('cell --weighted-side 8' if k=='dense' else k)
        names.append(k)
    run.MODES['links']=run.MODES['cell']+' --weighted-links'
    return names+['links']

def check(root):
    frozen=ref.load(root/'build/freeze.json')
    need(frozen==dict(source=run.files(root/'build'),binary=ref.sha(root/'build/world')),'changed build')
    emit('build',digest=c.comparison.fingerprint(frozen['source']),binary=frozen['binary'])

def scene(name):
    return (ref.W/'assets'/name).resolve()

def time(root,name,repeats):
    check(root)
    s=scene(name)
    h=ref.inputs(s)
    _,binary=c.godot(root,s,h)
    costs=c.time_modes(root,s,h,modes(),repeats,binary)
    need(ref.inputs(s)==h,'scene drift')
    check(root)
    return costs

def capture(root,name,picks=None):
    check(root)
    s=scene(name)
    hashes=ref.inputs(s)
    ext,_=c.godot(root,s,hashes)
    refs=c.load_refs(root,s,hashes)
    peaks={}
    ctrl={}
    cell={}
    exe=root/'build/world'
    for k in modes()[1:]+['godot']:
        with tempfile.TemporaryDirectory(dir=root) as temp:
            d=Path(temp)
            if k=='godot':
                images={i:run.rgb(ext/f'{i:06d}.png') for i in c.IDS}
            else:
                images=run.invoke(exe,s,k,33,0,d/'rgb',c.IDS)
            for i,pair in refs.items():
                c.score_pair(name,k,i,pair,images,ctrl,None)
                raw=np.stack([images[i],images[i+1]])
                if k=='cell':
                    cell[i]=raw
                    if picks is not None:
                        c.crop(picks.setdefault(name,{}),k,i,raw,ctrl[i][0],pair[0],ext)
                if k in ('jump','sparse','dense','links'):
                    delta=raw.astype('i2')-cell[i]
                    peak=[int(abs(x).max()) for x in (delta,delta[1]-delta[0])]
                    peaks[k,i]=max(peak)
                    emit('vs_cell',room=name,mode=k,pair=i,rms=run.pair_rms(delta),peak=peak)
            if k not in ('godot','ordered','O1@0'):
                text=subprocess.check_output([exe,'--legacy-packet','--scene',s/'scene.json','--out',d/'audit',
                         *run.MODES[k].split(),'--count',str(c.N),'--weighted-counts'],text=True)
                emit('diagnostic',room=name,mode=k,**dict(re.findall(
                    r'\b(weighted_hits|slopes|radiance|nonzero|table_bytes|table_us)=(\S+)',text)))
    need(ref.inputs(s)==hashes,'scene drift')
    check(root)
    return peaks

def rank(name,costs,peaks):
    """Retrospective, same-device, same reconstructed incident field only."""
    for budget in (0,1):
        eligible={'cell'}
        for k in ('jump','sparse'):
            if all(peaks[k,i]<=budget for i in c.common.PAIRS):eligible.add(k)
        for frames in (64,14400):
            totals={r['mode']:np.asarray(r['launch_first_by_run'])+(frames-1)*np.asarray(r['warm_by_run'])
                    for r in costs if r['mode'] in eligible}
            order=sorted(totals,key=lambda k:totals[k].mean())
            wins={k:int((totals[k]==np.minimum.reduce(list(totals.values()))).sum()) for k in order}
            emit('sampled_selection',room=name,max_codes=budget,frames=frames,
                 total_ms={k:float(totals[k].mean()) for k in order},wins=wins,
                 lowest_mean=order[0],unanimous=wins[order[0]]==len(totals[order[0]]))

def receiver(root,name,*,quality,build=None):
    """Matched follow-up with direct segment checks. Keep atomic audits off all clocks."""
    frozen=build or root
    check(frozen)
    exe=frozen/'build/world'
    s=scene(name)
    hashes=ref.inputs(s)
    modes()
    run.MODES['receiver']=run.MODES['cell']+' --weighted-receiver'
    keys=['O1@0','ordered','cell','links','receiver']
    if quality:
        pair=c.load_refs(root,s,hashes)[0]
        control={}
        for k in keys:
            with tempfile.TemporaryDirectory(dir=root) as tmp:
                d=Path(tmp)
                images=run.invoke(exe,s,k,2,0,d/'images',(0,1))
                c.score_pair(name,k,0,pair,images,control,None)
                if k=='receiver':
                    text=subprocess.check_output([exe,'--legacy-packet','--scene',s/'scene.json','--out',d/'audit',
                        *run.MODES[k].split(),'--count','1','--weighted-counts'],text=True)
                    emit('receiver_support',room=name,**dict(re.findall(
                        r'\b(primary_reads|primary_withheld|secondary_reads|secondary_withheld)=(\d+)',text)))
    else:
        for trial in (keys,reversed(keys)):
            for k in trial:
                with tempfile.TemporaryDirectory(dir=root) as tmp:
                    dest=Path(tmp)/'frames'
                    q=run.invoke(exe,s,k,c.N,0,dest)
                    rows=run.read(dest/'frames.csv')
                    t=np.diff(np.r_[float(rows[0]['begin_us']),[float(r['done_us']) for r in rows]])/1000
                    emit('receiver_clock',room=name,mode=k,ms=q['mean'],fps=q['fps'],
                         warm=q['after_first'],gpu=q['gpu'],metal=q['metal'],rss=q['rss'],
                         launch=q['launch_first'],p95_99_max=np.percentile(t,[95,99,100]).tolist(),
                         ac=all("from 'AC Power'" in x for x in q['power']))
    need(ref.inputs(s)==hashes,'scene drift')
    check(frozen)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--receiver',action='store_true',help='also measure direct receiver link queries')
    p.add_argument('--plate',type=Path,help='optional new inspection PNG')
    p.add_argument('--repeats',type=int,default=4)
    a=p.parse_args()
    need(a.repeats>=2 and a.repeats%2==0,'use even repeat count')
    if os.getenv('ASPECT_TRANSFER_WORKER')!='1':
        def worker(root):
            os.environ['ASPECT_TRANSFER_WORKER']='1'
            args=['--plate',a.plate.resolve()] if a.plate else []
            if a.receiver:args.append('--receiver')
            c.scratch.execute([sys.executable,'-B',Path(__file__).resolve(),'--repeats',str(a.repeats),*args],root)
        return c.scratch.managed(worker)
    root=Path(os.environ['ASPECT_SCRATCH'])
    run.build(root/'build')
    for name in c.ROOMS:c.references(root,scene(name))
    clocks={name:time(root,name,a.repeats) for name in c.ROOMS}
    if a.receiver:
        for quality in (False,True):
            for name in c.ROOMS:receiver(root,name,quality=quality)
    picks={} if a.plate else None
    for name in c.ROOMS:rank(name,clocks[name],capture(root,name,picks))
    if a.plate:c.plate(a.plate,picks,"O1","Weighted cells")

if __name__=='__main__':sys.exit(main())
