"""Time complete native frames separately from probe dispatch and agreement."""
import argparse,hashlib,re,shlex,subprocess,sys
sys.dont_write_bytecode=True
from town import common,comparison,need,np,run,scratch

base=run.MODES['legacy']+' --optical-effort 1'
ordered=base+' --ordered-landings'
routes={'O1':base,'ordered':ordered}
for mode in ('cell','jump'):
    for label,opts in [('', ''),('Any',' --weighted-any'),('Wave',' --weighted-any --weighted-waves')]:
        routes[mode+label]=ordered+' --weighted '+mode+opts
run.MODES.update(routes)

def time(t,exe,s):
    power=run.power().splitlines()[0]
    print('power',power,flush=True)
    rows={k:[] for k in routes}
    for j in range(4):
        order=list(routes)
        if j>=2:order=order[4:]+order[:4]
        for k in order[::1-2*(j%2)]:
            d=t/f'{j}-{k}'
            q=run.invoke(exe,s,k,64,0,d)
            need(all(a.splitlines()[0]==power for a in q['power']),'power transition')
            rr=run.read(d/'frames.csv')
            dt=np.diff([float(rr[0]['begin_us'])]+[float(r['done_us']) for r in rr])/1000
            rows[k].append((dt,q))
    splits={k:[] for k in routes}
    for j in range(2):
        for k in list(routes)[::1-2*j]:
            splits[k].append(common.split(exe,s,None,k,64,t/f'split-{j}-{k}')['return_gpu_ms'])
            need(run.power().splitlines()[0]==power,'power transition')
    print('whole fps low high p95 p99 GPU startup RSS Metal split1 split2')
    for k,group in rows.items():
        d=np.array([v for v,_ in group])
        col=lambda name:np.mean([q[name] for _,q in group])
        print(k,np.round([d.mean(),1000/d.mean(),min(d.mean(1)),max(d.mean(1)),
                    *np.percentile(d,[95,99],method='higher'),col('gpu'),col('launch_first'),
                    col('rss')/1e6,col('metal')/1e6,*splits[k]],5),flush=True)

def verify(t,exe,s):
    ids=(0,1,31,32,62,63)
    cell=None
    for k,opts in routes.items():
        if k in ('O1','ordered'):continue
        d=t/('audit-'+k)
        cmd=[exe,'--legacy-packet','--scene',s/'scene.json','--out',d,'--count','64','--weighted-counts',*shlex.split(opts)]
        txt=subprocess.check_output(cmd,text=True)
        print(k,re.findall(r'(?:weighted_hits|nonzero|slopes|radiance|table_us|table_bytes|angular_\w+)=\S+',txt))
        need('angular_disagreements=0\n' in txt or '--weighted-any' not in opts,'mask discrepancy')
        field=np.fromfile(d/'weighted.f16',dtype='<f2').astype('f4')
        need(np.isfinite(field).all(),'nonfinite field')
        if cell is None:cell=field
        print('final field peak',abs(cell-field).max())
        images=run.invoke(exe,s,k,64,0,t/('image-'+k),ids,paths_only=True)
        if k=='cell':control=images
        h=hashlib.sha256()
        errs=[]
        for i in ids:
            a=run.rgb(images[i])
            need(a.shape==(2160,3840,3),'resolution')
            if i<62:h.update(hashlib.sha256(a.tobytes()).digest())
            delta=a.astype('i2')-run.rgb(control[i])
            if i%2:
                errs.append([abs(z).max() for z in (prev,delta,delta-prev)]+
                            [np.square(z,dtype='f4').mean()**.5 for z in (prev,delta,delta-prev)])
            prev=delta
        print('RGB',h.hexdigest()[:16], 'max spatial pair and change peaks/RMS',np.max(errs,axis=0),flush=True)

def main(t):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rooms',nargs='+',default=['first','second','town_view'])
    p.add_argument('--steps',nargs='+',choices=['time','verify'],default=['time','verify'])
    args=p.parse_args()
    exe=t/'engine/world'
    run.build(exe.parent)
    print('engine',comparison.fingerprint(run.files(exe.parent)),flush=True)
    for room in args.rooms:
        scene=run.W/'assets'/room
        hashes=run.inputs(scene)
        print(room,comparison.fingerprint(hashes),run.changes(scene,64),flush=True)
        for step in args.steps:
            dict(time=time,verify=verify)[step](t/room,exe,scene)
        need(hashes==run.inputs(scene),'input drift')

if __name__=='__main__':sys.exit(scratch.managed(main))
