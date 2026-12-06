"""Truck Town joint screen. Aggregate CSV to stdout, diagnostics to stderr."""
import argparse, csv, subprocess, sys, tempfile
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmark'))
import common, comparison, run, scratch
from run import np,need
scene=run.W/'assets/town_view'
ids=(0,1,31,32)
tiers=['fast','quality','indirect']
# Pin the original comparison, independent of the player preset.
o=run.LEGACY+' --optical-effort 1'
modes=dict(default=run.LEGACY,O1=o,small=o+' --shadow-size 128',
           large=o+' --shadow-size 1024',hard=o+' --beam-side 0',direct=o+' --bypass')
run.MODES.update({k:v for k,v in modes.items() if k!='default'})
def route(k):return 'legacy' if k=='default' else k
order=list(modes)+tiers
def note(*x):print(*x,file=sys.stderr,flush=True)
def godot(dest,k,capture):
    args=[sys.executable,run.W/'third-party/run.py',scene,k,'capture' if capture else 'rate',dest]
    if capture:args+=['--poses',','.join(map(str,range(33))),'--save','0,1,31,32']
    with tempfile.TemporaryFile(mode='w+t') as f:
        p=subprocess.run(args,stdout=f,stderr=subprocess.STDOUT)
        if p.returncode:
            f.seek(0)
            raise RuntimeError(f.read()[-2500:])
    m=run.load(dest/'receipt.json')
    need(m['inputs']==run.inputs(scene) and m['poses']==list(range(33 if capture else 64))
         and m['tier']==k and m['exit']==0,'Godot mismatch')
    return m
def timing(t):
    exe=t/'build/world'
    run.build(exe.parent)
    note('engine',comparison.fingerprint(run.files(exe.parent)),'inputs',comparison.fingerprint(run.inputs(scene)),run.changes(scene,64))
    results={k:[] for k in order}
    for i in range(4):
        for k in (order if i%2==0 else order[::-1]):
            d=t/f'time-{i}-{k}'
            if k in tiers:
                m=godot(d,k,False)
                q=dict(launch_first=m['launch_to_first_ms'],rss=m['max_rss_bytes'],metal=m['device_bytes'],
                       power=[m['power_before'],m['power_after']],device=m['binary_sha256'])
            else:q=run.invoke(exe,scene,route(k),64,0,d)
            rows=run.read(d/'frames.csv')
            dt=np.diff([float(rows[0]['begin_us'])]+[float(r['done_us']) for r in rows])/1000
            need(len(dt)==64,'short rate run')
            note(k,round(dt.mean(),4),[v.splitlines()[0] for v in q['power']],q['device'])
            results[k].append((dt,q))
    table={}
    for k,seq in results.items():
        a=np.array([x for x,q in seq])
        p95,p99=np.percentile(a,[95,99],method='higher')
        table[k]=dict(mean_ms=a.mean(),fps=1000/a.mean(),best_ms=a.mean(1).min(),slowest_ms=a.mean(1).max(),
                      p95_ms=p95,p99_ms=p99,max_ms=a.max(),after_first_ms=a[:,1:].mean(),
                      launch_ms=np.median([q['launch_first'] for _,q in seq]),
                      rss_mb=max(q['rss'] for _,q in seq)/1e6,device_mb=max(q['metal'] for _,q in seq)/1e6)
        if k in modes:note(k,'split',common.split(exe,scene,None,route(k),64,t/f'split-{k}'))
    return table

def score(t,table,args):
    refs={}
    for i in (0,31):
        r,m=common.ref.checked(t/f'town_view{i}.npy',run.inputs(scene),i)
        refs[i]=r
        note('noise',i,run.pair_rms((r[1].astype('i2')-r[2])*.5),m['events'][0]['version'])
    baseline={}
    for k in order:
        dest=t/f'still-{k}'
        if k in tiers:
            m=godot(dest,k,True)
            need(all(run.sha(dest/f'{i:06d}.png')==m['png'][str(i)] for i in ids),'Godot capture')
            f={i:run.rgb(dest/f'{i:06d}.png') for i in ids}
        else:f=run.invoke(t/'build/world',scene,route(k),33,0,dest,ids)
        for label,i in [('smooth',0),('jump',31)]:
            rgb=np.stack([f[i],f[i+1]])
            q,_=run.measure(rgb,refs[i])
            baseline.setdefault(i,rgb)
            delta=rgb.astype('i2')-baseline[i]
            note(k,label,'worst',q['worst'],'delta vs default max',abs(delta).max(),'changed',np.any(delta,axis=-1).sum())
            for channel,x in zip(['rgb','change','tile','change_tile'],[*q['rms'],*(w[0] for w in q['worst'])]):
                table[k][label+'_'+channel]=x
    if args.flip or args.blind:
        import town_review
        if args.flip:
            with args.flip.open('x') as f:
                town_review.screen(t,order,refs,f)
        if args.blind:
            town_review.inspect(t,refs,*args.blind)
    if args.patch:
        import town_patch
        with tempfile.TemporaryDirectory(dir=t) as p:
            town_patch.compare(t,town_patch.patch(Path(p)))
    writer=csv.DictWriter(sys.stdout,fieldnames=['mode',*table['default']],lineterminator='\n')
    writer.writeheader()
    for k,row in table.items():writer.writerow(dict(mode=k,**{j:round(x,5) for j,x in row.items()}))

def main(t):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--flip',type=Path,help='new aggregate FLIP CSV')
    parser.add_argument('--blind',nargs=2,choices=order,help='temporary A/B still inspection')
    parser.add_argument('--patch',action='store_true',help='also isolate indirect light in the road crop')
    args=parser.parse_args()
    h=run.inputs(scene)
    with tempfile.TemporaryFile(mode='w+t') as log:
        p=subprocess.run([sys.executable,'-B',common.__file__,scene,t,'draw','--spp','16'],stdout=log,stderr=subprocess.STDOUT)
        if p.returncode:
            log.seek(0)
            raise RuntimeError(log.read()[-2500:])
    score(t,timing(t),args)
    need(h==run.inputs(scene),'input drift')

if __name__=='__main__':
    sys.exit(scratch.managed(main))
