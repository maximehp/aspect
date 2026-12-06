"""Paired live checks. Ordinary invocation disposes all intermediate files."""
import argparse, ctypes, hashlib, json, os, signal, subprocess, sys, time
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
HOST=HERE.parent/'godot'
WORLD=HERE.parents[1]
sys.dont_write_bytecode=True
sys.path.insert(0,str(WORLD/'benchmark'))
from scratch import managed
FRAMES=(145,146,274,275)
def require(ok,msg):
    if not ok: raise ValueError(msg)
def load(path):return json.loads(path.read_text())
def power():return subprocess.check_output(['pmset','-g','batt'],text=True).splitlines()[0]
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def peak(pid):
    # Darwin PROC_PIDTASKINFO. The first two fields are virtual and resident size.
    lib=ctypes.CDLL('/usr/lib/libproc.dylib')
    data=(ctypes.c_uint64*12)()
    return data[1] if lib.proc_pidinfo(pid,4,0,data,ctypes.sizeof(data))==ctypes.sizeof(data) else 0

def run(a,root,route,name,capture=False):
    work=root/name
    out=root/(name+'out')
    mode='godot' if route in ['original','audit'] else 'aspect'
    cmd=[sys.executable,'-B',str(HOST/'launch.py'),'--work',str(work),'--mode',mode]
    for key in ['godot','game','cache']:
        if x:=getattr(a,key):cmd += ['--'+key,str(x.resolve())]
    if route=='native':cmd.append('--native')
    cmd+=['--qa','--output',str(out),'--count','321']
    if a.offscreen:cmd+=['--swap','no']
    if capture:
        cmd+=['--save',','.join(map(str,(*FRAMES,302)))]
        if a.movie:cmd+=['--movie-step','2']
    start=power()
    rss=0
    log=root/(name+'.log')
    with log.open('w') as f,subprocess.Popen(cmd,stdout=f,stderr=subprocess.STDOUT,
            env=dict(os.environ,ASPECT_NATIVE_ONLY=str(int(route=='original')),
                     ASPECT_HARD_RAYS=getattr(a,'hard_rays','0')),start_new_session=True) as child:
        try:
            deadline=time.monotonic()+300
            while child.poll() is None:
                if time.monotonic()>deadline: raise ValueError('game timeout')
                if (out/'pid').exists() and (pid:=(out/'pid').read_text().strip()):
                    rss=max(rss,peak(int(pid)))
                time.sleep(.025)
            require(child.returncode==0,log.read_text()[-1800:])
        except BaseException:
            try:os.killpg(child.pid,signal.SIGTERM)
            except ProcessLookupError:pass
            try:child.wait(timeout=2)
            except subprocess.TimeoutExpired:os.killpg(child.pid,signal.SIGKILL)
            raise
    r=load(out/'rows.json')
    r.update(rss=rss,power=[start,power()],route=route,capture=capture)
    (out/'rows.json').write_text(json.dumps(r))
    return r,out

def stats(data):
    return [round(float(v),3) for v in [np.mean(data),*np.percentile(data,[50,95,99,100])]]
def report(r):
    rows=r['rows']
    require(len(rows)==321 and rows[-1]['gems']==1 and rows[-1]['sim_tick']>700,'incomplete gameplay')
    require(r['physics']==200 and r['render_scale']==1 and r['msaa']==0,'changed native workload')
    print(r.get('route',r['mode']),r.get('power'),r['device'],'window',r['window'],
          'pickup',next(x['frame'] for x in rows if x['gems']),
          'distinct states',len({x['state'] for x in rows}),'distinct poses',len({x['pose'] for x in rows}),
          'max visible draws',max(x['draws'] for x in rows),flush=True)
    if r.get('capture'):return
    for label,seq in [('all',rows),('playing',[x for x in rows if x['sim_tick']])]:
        ms=np.array([x['interval_us']/1000 for x in seq])
        print(label,len(seq),'mean,p50,p95,p99,max ms',stats(ms),'FPS',round(1000/ms.mean(),2),
              'late',int((ms>25/6).sum()))
    if 'gpu_ms' in rows[-1]['metrics']:
        for late in (False,True):
            seq=[x for x in rows if x['sim_tick'] and (x['interval_us']>25000/6)==late]
            if seq:print('active late' if late else 'active on time',len(seq),'interval, GPU, translation means ms',
                np.mean([x['interval_us']/1000 for x in seq]),*[np.mean([x['metrics'][k] for x in seq]) for k in ('gpu_ms','translate_ms')])
    print('level to first drain ms',r['level_us']/1000,'action to drain ms',
          stats([x['action_us']/1000 for x in rows if x['action']]),
          'host RD and sampled RSS MB',max(x['device'] for x in rows)/1e6,r.get('rss',0)/1e6)
    if 'drain_us' in rows[0]:
        print('Probe only. First and repeated drain ms',*[stats([x[k]/1000 for x in rows]) for k in ('drain_us','idle_us')])
    for k in ('host_cpu_ms','host_gpu_ms'):
        v=[x[k] for x in rows if x.get(k,0)>0]
        print(k,len(v),stats(v) if v else 'missing')
    for k in sorted(rows[-1]['metrics']):
        if k.endswith(('_ms','_bytes')):
            print(k,stats([x['metrics'][k] for x in rows if k in x['metrics']]))
    print(flush=True)

def compare(a,b,poses=True):
    for k in ['state','sim_tick','gems','action']+(['pose'] if poses else []):
        dif=[i for i,(x,y) in enumerate(zip(a['rows'],b['rows'],strict=True)) if x[k]!=y[k]]
        require(not dif,f'{k} mismatch count {len(dif)} first {dif[:4]}')
    if poses:
        def packet(r):
            root=Path(r['packet'])
            return {p.name:sha(p) for p in root.iterdir() if p.is_file() and p.suffix in ('.json','.bin','.png')}
        require(packet(a)==packet(b),'translated asset difference')

def main(a,t):
    base=translated=None
    paths=[]
    results=[]
    for i,route in enumerate(a.routes):
        r,path=run(a,t,route,f'r{i}',a.capture)
        if base is not None:compare(base,r,False)
        else:base=r
        if route!='original':
            if translated is not None:compare(translated,r)
            else:translated=r
        paths.append(path)
        results.append(r)
    for r in results:
        report(r)
        if r is not base and not a.capture:
            x,y=[sum(u['interval_us'] for u in s['rows']) for s in (base,r)]
            print(r['route'],'time divided by',base['route'],round(y/x,3),'check optical differences and physical scores separately')
    if not a.capture:
        for route in dict.fromkeys(a.routes):
            group=[r for r in results if r['route']==route]
            if len(group)<2:continue
            rows=[x for r in group for x in r['rows']]
            for label,seq in [('all',rows),('playing',[x for x in rows if x['sim_tick']])]:
                v=np.array([x['interval_us']/1000 for x in seq])
                print(route,'pooled',label,len(v),'mean,p50,p95,p99,max ms',stats(v),'FPS',1000/v.mean(),'late',int((v>25/6).sum()))
    if a.capture and a.routes==['original','audit','native','tcp']:
        for i,j in [(0,1),(2,3)]:
            for f in (*FRAMES,302):
                name=f'{f:04}.png'
                require(sha(paths[i]/name)==sha(paths[j]/name),f'{name} store mismatch')
        if a.movie:
            for f in range(0,321,2):
                name=f'{f:04}.jpg'
                require(sha(paths[2]/name)==sha(paths[3]/name),f'{name} HUD mismatch')
        print('Original/audit and native/copy sampled store parity passed')
        base=results[1]
        paths=paths[1:3]
    if a.capture:
        require(len(paths)==2 and (a.routes[0]=='audit' or len(results)==4),'capture requires audit and one Aspect route')
        import evidence
        for path in paths:
            digest=hashlib.sha256()
            for i in (*FRAMES,302):digest.update((path/f'{i:04}.png').read_bytes())
            print(path.name,'sampled PNG SHA256 across clocks',digest.hexdigest())
        if a.reference:
            subprocess.run([str(a.blender),'-b','--factory-startup','--python-exit-code','1',
                '-P',str(HERE/'physical.py'),'--',base['packet'],str(paths[0]),str(t/'ref')],check=True,stdout=subprocess.DEVNULL)
            evidence.score(paths,t/'ref')
        if a.export:evidence.media(paths,a.export,a.movie)
    print('First game baseline has no earlier comparable Aspect unless listed in world/adapters/comparison/README.md. See that report for historical clocks, physical assumptions and feature gaps. No matched-quality speed claim.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('routes',nargs='+',choices=['original','audit','tcp','native'])
    for k in ('game','godot','cache','export'):p.add_argument('--'+k,type=Path)
    for k in ('capture','reference','movie','offscreen'):p.add_argument('--'+k,action='store_true')
    p.add_argument('--blender',type=Path,default='/Applications/Blender.app/Contents/MacOS/Blender')
    a=p.parse_args()
    if not a.capture and (a.reference or a.export or a.movie):p.error('use --capture for visual checks')
    sys.exit(managed(lambda t:main(a,t)))
