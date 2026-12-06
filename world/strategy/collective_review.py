"""Recompute paired gates from aggregate native tables. See COLLECTIVE.md for exclusions."""
import sys
sys.dont_write_bytecode=True
from collective import here,csv,f,np

# Prior high-count direct CPU sites from CONTOUR_FRONTIER and MOMENT.
witness={
    'town':dict(opening=(40,42,14),pooled=(20,10,2)),
    'second':dict(pooled=(3,3,4),opening=(208,186,160),change=(108,63,29),neighbor=(186,126,51),
                  event=(91,72,56),transfer=(86,48,27),local=(35,31,24))}

def status(row,base,key):
    if not row.get(key+'_spatial'):return 'unmeasured'
    worse=[]
    for m in f.metrics:
        a,b=(float(q[key+'_'+m]) for q in [row,base])
        if a>b+max(.02*b,1 if 'Peak' in m else .05):worse.append(m)
    return ','.join(worse) or 'pass'

def veto(row,base,hardware,scene):
    if not row.get('opening'):return 'unmeasured'
    lost=[]
    for k in ['contact','edge',*witness[scene]]:
        def rgb(q):return np.array(q[k].split(),int)
        ref=witness[scene].get(k,rgb(row)[3:])
        def error(q):return abs(rgb(q)[:3]-ref).max()
        if error(row)>32>=min(error(base),error(hardware)):lost.append(k)
    if row.get('cpu'):
        a,b=np.array(row['rgb'].split(),int).reshape(2,3)
        c=np.array(row['cpu'].split(),int)[:3]
        if abs(b-c).max()>32>=abs(a-c).max():lost.append('extreme vs N')
    return ','.join(lost) or 'none identified'

def review(scene):
    with (here/f'collective_{scene}.csv').open() as h:
        data={q.pop('mode'):q for q in csv.DictReader(h)}
    context={'town':'8.31/120.35 and 703.14/1.42','second':'10.23/97.78 and 960.02/1.04','sponza':'9.18/108.99 and 1414.66/0.71'}
    print(scene,'earlier Godot point and Cycles8 ms/FPS (different optics and clocks)',context[scene])
    print('Native ms / FPS, speed relative to ordinary S and previous N, modelled process ms / FPS over 64 frames, paired model / physical failures and local losses. See COLLECTIVE.md for limitations.')
    for k,r in data.items():
        if not r.get('mean'):continue
        n,s=data['N'+k[1:]],data['S'+k[1:]]
        v=float(r['mean'])
        q=[v,1000/v,float(s['mean'])/v,float(n['mean'])/v,v+float(r['startup'])/64]
        q.append(1000/q[-1])
        if scene=='sponza':
            limits=[15,20,65,85,22,28,255]
            fails=[m for m,u in zip('spatial motion tile tileMotion crop cropMotion cropPeak'.split(),limits)
                   if not r.get(m) or float(r[m])>u]
            tests=['broad '+(','.join(fails) or 'within limits')]
        else:
            tests=[status(r,n,a) for a in ('model','cycles')]+[veto(r,n,s,scene)]
        print(k,*[f'{x:.3f}' for x in q],' / '.join(tests))

if __name__=='__main__':
    for name in sys.argv[1:] or ('town','second','sponza'):review(name)
