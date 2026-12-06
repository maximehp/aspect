"""Compute paired native cost and screens from compact receiver-policy tables."""
import sys
sys.dont_write_bytecode=True
from collective_review import status,veto,f,here,csv
from math import floor
external={'town':'8.31/120.35 and 703.14/1.42','second':'10.23/97.78 and 960.02/1.04','sponza':'9.18/108.99 and 1414.66/.71'}

def table(path):
    with path.open() as h:return {r.pop('mode'):r for r in csv.DictReader(h)}

def price(r,life=None):return float(r['mean'])+(float(r['pre'])/life if life else 0)
def pair(v):return f'{v:.2f}/{1000/v:.2f}'

def report(scene):
    path=here/('policy_'+scene+'.csv')
    data=table(path)
    print(scene,'earlier Godot point and Cycles8 ms/FPS',external[scene],'different optics and clocks')
    print('Key, ms/FPS, S/current, N/current, modeled 64 and 3600 frames ms/FPS, paired model, paired physical, strict >32 local veto (see smaller losses in POLICY.md)')
    for k,r in data.items():
        if not r.get('mean'):continue
        base=data['N'+k[1:]];hardware=data['S'+k[1:]]
        t=price(r)
        print(k,pair(t),round(price(hardware)/t,3),round(price(base)/t,3),
              pair(price(r,64)),pair(price(r,3600)),status(r,base,'model'),status(r,base,'cycles'),
              veto(r,base,hardware,scene))
    if scene=='second':
        print('Known loss despite strict guard. At (811,547) pose 7, Cycles512 is 35/31/24 and N64 is 43/38/29.')
        print('These measured routes instead give 3/3/4:',[k for k,r in data.items() if r.get('local','').split()[:3]==['3','3','4']])
        print('C64 and F64 also worsen (1651,96) pose 1 from 55/47/39 to 60/51/42 against 55/47/39.')
    modes={k:r for k,r in data.items() if k.endswith('64') and r.get('mean')}
    if scene!='sponza':
        all_costs={k:r for k,r in data.items() if r.get('mean')}
        for ref in ('model','cycles'):
            print(ref,'individual ceiling screens before local veto')
            for t,v in f.tiers(ref):
                passed=[k for k,r in all_costs.items() if r.get(ref+'_spatial') and f.worst({j:float(x) for j,x in r.items() if j.startswith(ref+'_')},ref,v)<=1]
                print(t,' '.join(sorted(passed,key=lambda k:price(data[k]))) or 'none')
    for life in (None,64,3600):
        best=min(modes,key=lambda k:price(data[k],life))
        print('cost only',life,best,pair(price(data[best],life)),{k:round(price(data[k],life)/price(data[best],life),3) for k in ('E64','R64','A64','C64') if k in data})
    for key in ('N64','E64','O64','G64','S64'):
        candidate=modes['F64'];base=modes[key]
        delta=price(base)-price(candidate)
        if delta>0:
            print('F beats',key,'after this many completed frames at these sample means (assembly / all pre-frame)')
            print(*[max(1,1+floor((float(candidate[z])-float(base[z]))/delta)) for z in ('compile','pre')])
    for stem in ('material','forced','rejoin'):
        q=path.with_name(path.stem+'_'+stem+'.csv')
        if q.exists():
            for k,r in table(q).items():
                if r.get('mean'):print(stem,k,pair(price(r)),pair(price(r,64)),pair(price(r,3600)))
    audit=path.with_name(path.stem+'_audit.csv')
    if not audit.exists():return
    totals={}
    for name,r in table(audit).items():
        row=totals.setdefault(name.split('-')[0],{})
        for k,x in r.items():row[k]=row.get(k,0)+int(x or 0)
    for k,row in totals.items():
        rays=sum(row.get(x,0) for x in ('ordinaryQueries','tileQueries','proposalQueries','residualQueries','warpQueries'))
        conflict=sum(v for x,v in row.items() if x.endswith('Open') or x=='openSitesBlocked')
        print(k,'traversals',rays,'omission conflicts',conflict,'chain, tile, walk-open',row.get('chainSites',0),row.get('wholeSites',0)+row.get('witnessSites',0),row.get('openSites',0))
if __name__=='__main__':
    for scene in sys.argv[1:] or external:report(scene)
