"""All 1024 indoor poses. Private completion and short window delivery are separate."""
import argparse,csv,hashlib,json,os,re,subprocess,tempfile,time
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
engine=Path(os.getenv('ASPECT_ENGINE',root/'engine/world')).resolve()
flags=(root/'default.args').read_text().split()
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--window',action='store_true')
window=p.parse_args().window
count=32 if window else 1024
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def stats(x):
    return dict(mean=float(np.mean(x)),p95=float(np.percentile(x,95)),p99=float(np.percentile(x,99)),maximum=float(max(x)))
def power():return subprocess.check_output(['pmset','-g','batt'],text=True).strip()
source={p.name:sha(p) for p in sorted(engine.parent.iterdir()) if p.suffix in ('.h','.metal','.mm','.sh')}
report=dict(options=flags,window=window,count=count,source=source,binary=sha(engine))
for name in ('first','second'):
    scene=root.parent/'benchmarks/aspect-world/assets'/name
    poses=json.loads((scene/'frames.json').read_text())[:count]
    assert len(poses)==count
    distinct={k:len({json.dumps(f[k]) for f in poses}) for k in ('eye','forward','light','light2','power','power2','tint','offsets')}
    assert all(v==count for v in distinct.values()),distinct
    with tempfile.TemporaryDirectory() as t:
        out=Path(t)/'run'
        cmd=[engine,'--scene',scene/'scene.json','--out',out,'--count',str(count),*flags]
        if window:cmd+=['--window','--play']
        before=power();start=time.monotonic()
        log=subprocess.check_output(cmd,text=True)
        elapsed=time.monotonic()-start;after=power()
        rows=list(csv.DictReader((out/'frames.csv').open()))
        assert [int(r['frame']) for r in rows]==list(range(count))
        assert 'capture=0' in log and 'native=3840x2160' in log and not list(out.glob('*.png'))
        def col(k):return np.array([float(r[k]) for r in rows])
        b,u,s,d=[col(k+'_us')/1000 for k in ['begin','updated','submitted','done']]
        gaps=np.diff(np.r_[b[0],d])
        result=dict(power=[before,after],device=next(x for x in log.splitlines() if x.startswith('device=')),
            inputs={x:sha(scene/x) for x in ('scene.json','frames.json')},distinct=distinct,
            csv=sha(out/'frames.csv'),process_s=elapsed,admission_ms=b[0],startup_first_ms=d[0],first_interval_ms=gaps[0],
            completion_ms=stats(gaps),fps=1000/gaps.mean(),misses=int((gaps>25/6).sum()),
            gpu_ms=stats(col('gpu_ms')),update_ms=stats(u-b),submit_after_update_ms=stats(s-u),
            wait_ms=stats(d-s),between_ms=stats(b[1:]-d[:-1]),metal_bytes=int(max(col('allocated_bytes'))),
            rss_bytes=int(re.search(r'maxrss_bytes=(\d+)',log)[1]))
        if window:
            events=list(csv.DictReader((out/'present.csv').open()))
            stamps={int(r['iteration']):float(r['present_s']) for r in events}
            valid=sorted(set(x for x in stamps.values() if x>0))
            result.update(callbacks=len(events),positive_distinct=len(valid),missing_or_zero=[i for i in range(count) if stamps.get(i,0)<=0],
                presentation_gaps_ms=stats(np.diff(valid)*1000) if len(valid)>1 else None,drained='pending_callbacks=0' in log)
        report[name]=result
print(json.dumps(report,indent=2))
