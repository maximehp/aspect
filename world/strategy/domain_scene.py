"""Moving chair apertures, adapted from Jay-Artist's Country Kitchen, CC BY 3.0.
Keep assets/second/LICENSE.txt and derivative notes in DOMAIN_SCENE.md.
"""
import sys
sys.dont_write_bytecode=True
from finite import run,np,math,json,shutil,Path,need
source=run.W/'assets/second'
crop=(480,480)  # (y,x) frozen from independent geometry, see domain_visibility.py

def unit(v):
    return v/np.linalg.norm(v)

def prepare(d,name='second'):
    need(name=='second','unknown development workload')
    s=run.load(source/'scene.json')
    fs=run.load(source/'frames.json')[:8]
    group=len(fs[0]['offsets'])
    for b in s['draws']:
        n=b['name']
        if n in ('Cushion1_0004','CushionTies_0001','CushionTies_0002','CushionTies_0003') or n.startswith('TableCross_') and int(n.split('_')[1])<=15:
            b['object']=group
    for i,f in enumerate(fs):
        t=i*.31
        f['offsets'].append([.032*math.sin(1.12*t),0,.027*math.cos(.8*t)])
        eye=np.array([1.64+.047*math.sin(.9*t),.78+.03*math.cos(t),.86+.036*math.sin(.67*t)])
        look=np.array([.23+.025*math.cos(.78*t),.21,-.80])
        forward=unit(look-eye);right=unit(np.cross(forward,[0,1,0]));up=np.cross(right,forward)
        f.update(eye=eye.tolist(),forward=forward.tolist(),right=(.79*right).tolist(),up=(.79*9/16*up).tolist(),
                 ambient=[0,0,0],light=[.13+.091*math.sin(t),.41+.03*math.cos(.72*t),-2.05+.033*math.cos(t)],
                 light2=[1.66+.15*math.cos(.7*t),1.75, .26+.13*math.sin(1.43*t)],
                 power=[33+4*math.cos(t),24,15],power2=[.42,.51,.63+.08*math.sin(t)])
    for variant in ('sphere','point'):
        p=d/variant;p.mkdir()
        for f in run.inputs(source):
            if f not in ('frames.json','scene.json'):
                (p/f).parent.mkdir(parents=True,exist_ok=True)
                shutil.copy2(source/f,p/f)
        for i,f in enumerate(fs):
            f['lights']=[dict(position=f['light'+k],power=f['power'+k],
                              radius=(.083+.012*math.cos(.24*i) if not k else .21) if variant=='sphere' else 0)
                         for k in ('','2')]
        (p/'scene.json').write_text(json.dumps(s))
        (p/'frames.json').write_text(json.dumps(fs))
