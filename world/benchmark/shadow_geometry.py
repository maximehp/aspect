"""Compare native hard shadow segments against a second grouping or chart tree."""
import argparse,json,re,subprocess,sys,tempfile
from pathlib import Path
sys.dont_write_bytecode=True
import hard
from hard import comparison,run,ref,np,need,scratch

def say(*args):print(*args,flush=True)
def command(exe,d,t,k,n,*flags):
    a=hard.public.power()
    log=subprocess.check_output([exe,'--scene',d/'scene.json','--out',t,*hard.routes[k].split(),'--count',str(n),*flags],text=True)
    b=hard.public.power()
    need('point_visibility=ray-segments shadow_maps=0' in log and 'submitted_map_triangles=0 map_draws=0' in log,'changed optical path')
    flags=hard.routes[k].split()
    run.verify_profile(flags,log,run.load(d/'scene.json'))
    owner='hardware-ties-unspecified' if '--hardware-landings' in flags else 'ordered' if '--ordered-landings' in flags else 'ceiling'
    need(f'nearest={owner} ' in log,'unexpected landing policy')
    mode={'native':0,'group':1,'charts':2,'opaque':3}[k]
    need((f'binary_mode={mode} ' in log) if mode else 'binary_mode=' not in log,'unexpected shadow mesh')
    return log,(a,b)
def check(exe,d,t,k,n):
    log,_=command(exe,d,t,k,n,'--beam-audit')
    counts={int(i):int(v) for i,v in re.findall(r'\bb(\d+)=(\d+)',log)}
    say('pixel segments',d.name,k,'primary/changed onward/changed',*[counts[i] for i in (0,3,6,9)])
def setup(exe,t):
    # An offset camera sees the slit shadow beyond both panels. Move the
    # point light by one ULP and translate the right panel independently.
    d=t/'slit';d.mkdir()
    v=[];ix=[];draws=[]
    for i,(l,r,z) in enumerate([(-6,6,4),(-1,0,2),(.00025,1,2)]):
        j=len(v)
        v.extend((x,y,z,0,0,-1,0,0) for x,y in [(l,-2),(r,-2),(r,2),(l,2),((l+r)/2,0)])
        for k in range(4):
            draws.append(dict(first=len(ix),count=3,material=k%2,object=i))
            ix.extend([j+k,j+(k+1)%4,j+4])
    np.array(v,'<f4').tofile(d/'vertices.bin')
    np.array(ix,'<u4').tofile(d/'indices.bin')
    m=[dict(base=[c,c,c,1],roughness=.65,metallic=0,cutoff=-1) for c in (.5,1)]
    (d/'scene.json').write_text(json.dumps(dict(materials=m,draws=draws)))
    frames=[dict(eye=[4,0,0],forward=[0,0,1],right=[1.5,0,0],up=[0,.84375,0],
                 lights=[dict(position=[1.0002604+x,0,0],power=[20]*3)],tint=[1]*3,ambient=[0]*3,
                 offsets=[[0]*3,[0]*3,[x,0,0]]) for x in (0,2**-23,-2**-23,0)]
    (d/'frames.json').write_text(json.dumps(frames))
    check(exe,d,t/'audit','charts',4)
    m[1]['cutoff']=.5
    (d/'scene.json').write_text(json.dumps(dict(materials=m,draws=draws)))
    r=subprocess.run([exe,'--scene',d/'scene.json','--out',t/'reject',*hard.routes['charts'].split(),'--count','1'],capture_output=True)
    need(r.returncode!=0 and b'requires opaque rigid' in r.stdout+r.stderr,'mask must decline')
    m[1]['triplanar']=dict(scale=[1,1,1],offset=[0,0,0],sharpness=1)
    for masked in (True,False):
        m[1]['cutoff']=.5 if masked else -1
        (d/'scene.json').write_text(json.dumps(dict(materials=m,draws=draws)))
        r=subprocess.run([exe,'--scene',d/'scene.json','--out',t/f'projection{masked}','--count','1'],capture_output=True)
        if masked:need(r.returncode!=0 and b'triplanar cutout coverage' in r.stderr,'projected mask must decline')
        else:need(r.returncode==0 and b'uses mesh UVs' in r.stderr,'opaque packet fallback must be explicit')

def service(exe,d,t,keys,rounds):
    n=64
    for rep in range(rounds):
        for k in keys[::1 if rep%2==0 else -1]:
            o=t/f'{k}-{rep}'
            log,power=command(exe,d,o,k,n,'--beam-batch','--stages')
            match=re.findall(r'batch=(\d) hash=(\d+) ms=([\d.]+)',log)
            hashes=[h for _,h,_ in match]
            need(len(match)==2*n and hashes[::2]==hashes[1::2],'batch permutation')
            if not rep and k==keys[0]:control=hashes
            gpu=np.array([float(x[-1]) for x in match]).reshape(-1,2)[1:].mean(0)
            rows=run.read(o/'frames.csv')[1:]
            prep,ret,camera=[np.mean([float(r[key]) for r in rows]) for key in ('map_gpu_ms','return_gpu_ms','gpu_ms')]
            build=next((x for x in log.splitlines() if x.startswith('binary_mode=')),'')
            say(d.name,k,power,build,'changed hashes',sum(x!=y for x,y in zip(hashes[::2],control[::2])),
                'prep return camera',prep,ret,camera,'batch',gpu,'prep + batch',prep+gpu)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rooms',nargs='+',default=['town_view','second'])
    p.add_argument('--actions',nargs='+',choices=['fixture','time','service','audit'],default=['fixture','time','service','audit'])
    p.add_argument('--rounds',type=int,default=4)
    variant=p.add_mutually_exclusive_group()
    variant.add_argument('--contract',action='store_true')
    variant.add_argument('--ceiling',action='store_true')
    variant.add_argument('--auto',action='store_true',help='compare automatic opaque specialization with dynamic masks on eligible opaque scenes')
    variant.add_argument('--hardware',action='store_true',help='separate native nearest-owner policy, unspecified depth ties')
    p.add_argument('--build',type=Path)
    p.add_argument('--opaque-only',action='store_true')
    a=p.parse_args()
    owner='--hardware-landings' if a.hardware else '--ceiling-landings' if a.ceiling else '--ordered-landings'
    base='--hard-rays '+owner+(' --mixed-opacity --contract-landings' if a.contract else '')
    keys=['native','opaque','group','charts']
    modes=dict(native=base,opaque=base+' --shadow-opaque',group=base+' --shadow-group',charts=base+' --shadow-charts')
    if a.auto:
        keys=keys[:2]
        modes.update(native='--hard-rays --dynamic-mask',opaque='--hard-rays')
    if a.opaque_only:keys=keys[:2]
    hard.routes.update(modes);run.MODES.update(modes)
    def work(t):
        build=a.build or t/'build'
        if not a.build:run.build(build)
        exe=build/'world'
        say('source',comparison.fingerprint(run.files(build)),modes)
        if 'fixture' in a.actions:setup(exe,t)
        for room in a.rooms:
            d=ref.W/'assets'/room
            for act in a.actions:
                if act=='fixture':continue
                with tempfile.TemporaryDirectory(dir=t) as q:
                    root=Path(q)
                    if act=='time':hard.times(exe,d,root,keys,a.rounds)
                    if act=='service':service(exe,d,root,keys,a.rounds)
                    if act=='audit':
                        for k in keys[1:]:check(exe,d,root/k,k,64)
                        if a.auto:
                            hard.routes['bare']=''
                            run.MODES['bare']='--hard-rays'
                            hard.audit(exe,d,root,[*keys,'bare'])
                            continue
                        hard.audit(exe,d,root,keys)
    return scratch.managed(work)
if __name__=='__main__':sys.exit(main())
