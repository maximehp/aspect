"""Reproduce paired, fixed-step gameplay on a Metal Mac. Keep aggregates only."""
import argparse, contextlib, hashlib, json, math, os, signal, statistics, subprocess, sys, tempfile, time
from pathlib import Path
sys.dont_write_bytecode=True
import play

MODES=('original','aspect','physical')
def stats(xs):
    xs=sorted(xs)
    if not xs:return None
    return dict(mean=statistics.mean(xs),p50=statistics.median(xs),
                p95=xs[math.ceil(.95*len(xs))-1],p99=xs[math.ceil(.99*len(xs))-1],maximum=max(xs))
def timing(rows):
    t=stats([r['us']/1000 for r in rows])
    return dict(t,n=len(rows),fps=1000/t['mean'],late=sum(r['us']>25000/6 for r in rows))

def summary(rows):
    hot=rows[1:]
    return dict(first_ms=rows[0]['us']/1000,first_engine_ms=rows[0].get('since_start',0)/1000,
        all=timing(rows),steady=timing(hot),play=timing([r for r in hot if r['tick']>=0]),
        action=stats([r['action']/1000 for r in hot if r['action']]),
        host={k:stats([r[k] for r in hot]) for k in ('draws','triangles','shadows','all_draws','all_primitives','gpu','rd','drain_us','probe_us')},
        bridge={k:stats([r['metrics'][k] for r in hot if k in r.get('metrics',{})])
                for k,v in hot[-1].get('metrics',{}).items() if type(v) in (int,float)},
        audit=hot[-1].get('audit'),startup=rows[0].get('audit'))

def read(out):
    rows=json.loads((out/'rows.json').read_text())
    # Godot issues an additional draw at interaction (353), after tick 71.
    if len(rows)!=296 or not all(r['f']==i and r['physics']==1+i*2-2*int(i>=177) for i,r in enumerate(rows)):
        raise RuntimeError('missing or shifted render')
    if rows[-1]['items']!=1 or not any(r['lit'] for r in rows) or len({r['bones'] for r in rows})<2:
        raise RuntimeError('gameplay or animation missing')
    return rows

def fingerprint(rows):
    keys='state bones tick physics camera lit joints items'.split()
    data=json.dumps([[r[k] for k in keys] for r in rows],separators=(',',':'))
    return hashlib.sha256(data.encode()).hexdigest()

def match(a,b,pose=False):
    for key in ('state','bones','tick','physics','camera','lit','joints','items')+(('pose',) if pose else ()):
        bad=[i for i,(x,y) in enumerate(zip(a,b)) if x[key]!=y[key]]
        if bad:raise RuntimeError(f'{key} mismatch at {bad[:8]}')

@contextlib.contextmanager
def control(project,plain):
    p=project/'project.godot'
    src=p.read_text()
    line='AspectHost="*res://addons/aspect/host.gd"'
    if plain:
        if line not in src:raise RuntimeError('unexpected extension config')
        p.write_text(src.replace(line,''))
    try:yield
    finally:
        if plain:p.write_text(src)

def run(project,out,mode,swap=True,capture=False,movie=False,label=None):
    out.mkdir()
    args,env=play.command(project,out,mode,True,swap,capture,movie)
    t=time.monotonic()
    with control(project,mode=='original'),(out/'console').open('w') as log:
        # macOS wait4 reports maximum RSS in bytes. Keep this per process.
        with subprocess.Popen(args,env=env,stdout=log,stderr=log) as proc:
            try:
                while True:
                    pid,status,usage=os.wait4(proc.pid,os.WNOHANG)
                    if pid:break
                    if time.monotonic()-t>600:raise TimeoutError(mode)
                    time.sleep(.1)
                proc.returncode=os.waitstatus_to_exitcode(status)
            except BaseException:
                proc.kill()
                raise
    log=(out/'console').read_text(errors='replace')
    if proc.returncode or (out/'failure').exists() or 'SCRIPT ERROR' in log or not (out/'rows.json').exists():
        raise RuntimeError(log[:1800]+log[-900:])
    rows=read(out)
    if not capture:
        print(json.dumps(dict(renderer=label or mode,trajectory=fingerprint(rows),swap=swap,peak_rss=usage.ru_maxrss,**summary(rows))),flush=True)
    return rows

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--only',choices=MODES,help='Time one renderer and verify its gameplay fingerprint against the published route.')
    p.add_argument('--block',action='store_true',help='Time only the optional direct shadow experiment, or include it in paired captures.')
    p.add_argument('--reverse',action='store_true',help='Run the three comparison modes in reverse order.')
    p.add_argument('--no-swap',action='store_true',help='Diagnostic only. Verify store updates separately.')
    p.add_argument('--visuals',type=Path,help='Separate untimed movie and stills in this directory (Pillow and FFmpeg required).')
    p.add_argument('--check-swap',action='store_true',help='Compare sampled native stores with an extra untimed run of each mode.')
    p.add_argument('--verify',type=Path,help='Run a reference script with disposable capture directory as sole argument.')
    a=p.parse_args()
    if a.block and (a.only or a.check_swap):p.error('run block and --check-swap or --only separately')
    if a.only and (a.verify or a.visuals or a.check_swap):p.error('--only is for timings')
    with tempfile.TemporaryDirectory(prefix='aspect-house-qa-') as d:
        root=Path(d)
        t=time.monotonic()
        project=play.setup(root,qa=True)
        print('Setup seconds',time.monotonic()-t,flush=True)
        if a.only or (a.block and not (a.visuals or a.verify)):
            if a.block:play.install_block(root,project)
            label=a.only or 'block'
            one=run(project,root/label,a.only or 'aspect',not a.no_swap,label=label)
            if fingerprint(one)!='cb47284c1cd44f71f1dd7659757c83cbebc66818a77c160d2a24c6084bf1653e':
                raise RuntimeError('route changed, do not reuse historical controls')
            return
        capture=bool(a.visuals or a.verify or a.check_swap)
        rows={}
        modes=MODES[::-1] if a.reverse else MODES
        for m in (('audit',)+modes if capture else modes):
            rows[m]=run(project,root/m,m,not a.no_swap,capture,bool(a.visuals and m!='audit'))
        for m in rows:match(rows['original'],rows[m])
        if capture:
            match(rows['aspect'],rows['physical'],True)
            match(rows['audit'],rows['aspect'],True)
            if a.check_swap:
                def stores(path):
                    return {p.name:hashlib.sha256(p.read_bytes()).digest() for p in path.glob('*.png')}
                for m in modes:
                    other=root/(m+'-alternate')
                    match(rows[m],run(project,other,m,a.no_swap,True),m!='original')
                    expected=stores(root/m)
                    if len(expected)!=len(play.SAMPLES)*(1 if m=='original' else 2) or stores(other)!=expected:
                        raise RuntimeError(f'{m} native store mismatch')
                    print(m,len(expected),'matching sampled stores')
            if a.block:
                play.install_block(root,project)
                blocked=run(project,root/'block','aspect',not a.no_swap,True,bool(a.visuals))
                match(rows['aspect'],blocked,True)
            if a.visuals:
                import visuals
                visuals.export([root/m for m in MODES]+([root/'block'] if a.block else []),a.visuals)
            if a.verify:subprocess.run([str(a.verify.resolve()),str(root)],check=True)
        print('Matched gameplay and joint states across all 296 native frames.')
if __name__=='__main__':
    for sig in (signal.SIGTERM,signal.SIGHUP):signal.signal(sig,lambda *_:sys.exit(143))
    main()
