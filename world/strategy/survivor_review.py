"""Summarize shipped aggregates or a candidate table. No GPU or captures."""
import csv,sys
from pathlib import Path
here=Path(__file__).parent
def read(path):
    if not path.exists():return {}
    with path.open() as f:return {r.pop('mode'):r for r in csv.DictReader(f)}
def speed(r):return f"{float(r['mean']):.2f} ms / {1000/float(r['mean']):.2f} FPS"
def review(path):
    rows=read(path)
    if path.stem.endswith('_audit'):
        print(path.stem)
        return review_audit(rows)
    if not rows or 'mean' not in next(iter(rows.values())):return
    scene=next(iter(rows.values()))['scene']
    prior=read(here/f'progress_{scene}.csv')
    point={'town':8.31,'second':10.23,'first':9.43,'sponza':9.18}[scene]
    print(path.stem,scene,'prior Godot point',f'{point:.2f} ms / {1000/point:.2f} FPS','different optics and possibly track')
    print('Previous 36',speed(prior['N64']),'and contact P',speed(prior['P64']),'prior track, original emitter size only')
    images=read(path.with_name(path.stem+'_images.csv'))
    if images:print('Independent split',images['split'])
    else:print('No independent comparison in this timing table.')
    print('Ratios are comparator mean / candidate. Verify precision, chronology and image gates separately.')
    for k,r in rows.items():
        if not r.get('mean'):continue
        ratios=[]
        for j in ('S'+k[1:],'G'+k[1:],'N'+k[1:],'H'+k[1:],'a'+k[1:],'q'+k[1:]):
            baseline=rows.get(j,{})
            if not baseline.get('mean') or baseline['n']!=r['n']:continue
            ratios.append(f"{j} {float(baseline['mean'])/float(r['mean']):.3f}x")
        text=''
        if k in images:
            text='RGB spatial/motion, crop and peak vs '+images[k]['against']+' '+str([images[k][j] for j in ('spatial','motion','crop','cropMotion','peak')])
        v=float(r['mean'])+float(r['pre'])/64
        print(k,speed(r),'p95',r['p95'],*ratios,text,f'64-frame model {v:.2f} ms / {1000/v:.2f} FPS')
    # Screen only. Retain local vetoes and split uncertainty separately.
    # No interpolation or claim of matched quality from paired ceilings.
    metric='spatial motion worst worstMotion crop cropMotion cropPeak'.split()
    for k in rows:
        if k not in images or not rows[k].get('mean'):continue
        peers=[j for j in rows if j[0] in 'SGgq' and j in images and rows[j].get('mean')]
        if not peers:continue
        t=float(rows[k]['mean'])
        faster=[j for j in peers if float(rows[j]['mean'])<=t]
        better=[j for j in peers if all(float(images[j][m])<=float(images[k][m]) for m in metric)]
        winner=min(better,key=lambda j:float(rows[j]['mean']),default=None)
        print(k,'ordinary/adaptive at least as fast',faster,'all seven image scores at least as good',better,
              'fastest ceiling ratio',round(float(rows[winner]['mean'])/t,3) if winner else 'unbracketed')
    audit=read(path.with_name(path.stem+'_audit.csv'))
    if len(sys.argv)>1:review_audit(audit)
def review_audit(audit):
    for k in dict.fromkeys(x.split('-')[0] for x in audit):
        q=[r for x,r in audit.items() if x.startswith(k+'-')]
        print(k,len(q),'states',{j:sum(int(r[j] or 0) for r in q) for j in q[0] if j not in ('witness','scene','radius','build') and any(r[j] for r in q)})

# Pool only matching scene, radius, clock length, power, mode and build.
# Keep the two execution orders from the same measured invocation.
# The image ceilings do not include local vetoes or a model-reference pass.
gates={'broad':(15,20,65,85,22,28,255),'working':(9,12,48,60,12,15,192),
       'close':(7,10,40,50,8,10,128),'strict':(6.8,10,40,50,6,8,96)}
fields='spatial motion worst worstMotion crop cropMotion cropPeak'.split()

def screen(paths):
    tables={};images={}
    for path in paths:
        data=read(path)
        shots=read(path.with_name(path.stem+'_images.csv'))
        for k,r in data.items():
            if not all(x in r for x in ('scene','build','radius')):continue
            key=(r['scene'],float(r['radius']),k,r['build'])
            if k in shots:images.setdefault(key,shots[k])
            if r.get('n')=='8' and r.get('run2'):
                family='exact challenge' if k[0] in 'ejsu' else 'ordinary' if k[0] in 'SGgq' else 'compiled'
                group=(*key[:2],r['power'],family)
                tables.setdefault(group,[]).append((key,r,path.stem))
    print('Two-order four-state early display screens only. No dense model, perception or local veto pass implied.')
    for group,rows in sorted(tables.items()):
        print(group,'missing images',[key[2] for key,r,_ in rows if key not in images])
        ranked=[]
        for key,r,name in rows:
            if key not in images:continue
            scores={q:max(float(images[key][x])/y for x,y in zip(fields,ceil)) for q,ceil in gates.items()}
            ranked.append((float(r['mean']),key[2],name,r,scores))
        show=lambda v:f'{v[1]} {v[2]} {speed(v[3])} working max {v[4]["working"]:.3f}'
        for q in gates:
            passed=[v for v in ranked if v[4][q]<=1]
            print(q,show(min(passed,key=lambda v:v[0])) if passed else 'empty')
        for budget in (40,160,800):
            within=[v for v in ranked if v[0]<=budget]
            print(budget,show(min(within,key=lambda v:v[4]['working'])) if within else 'empty')

if __name__=='__main__':
    names=[Path(x) for x in sys.argv[1:]] or sorted(p for p in here.glob('survivor_*.csv') if not p.stem.endswith(('_stages','_images')))
    for path in names:review(path)
    screen(names)
