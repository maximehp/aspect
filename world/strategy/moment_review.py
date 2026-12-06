"""Check frozen material tolerances, local vetoes, cost envelopes and tiers."""
import sys
sys.dont_write_bytecode=True
from moment import f,csv,here,np,need,argparse
import os
target=dict(town=dict(contact=[44,47,15],edge=[98,148,95],opening=[40,42,14]),
            second=dict(contact=[141,122,98],edge=[70,57,45],opening=[208,186,160],
                        change=[108,63,29],neighbor=[186,126,51]))
target["direct"]=target["second"]

def load(name):
    with (f.Path(os.getenv('ASPECT_MOMENT_TABLES',here))/('moment_'+name+'.csv')).open() as h:
        return {r['mode']:r for r in csv.DictReader(h)}
def fail(r,b,ref):
    gaps={}
    for m in f.metrics:
        q=ref+'_'+m
        limit=float(b[q])
        limit+=max(.02*limit,1 if m.endswith('Peak') else .05)
        if float(r[q])>limit:gaps[m]=round(float(r[q])/limit,3)
    return gaps
def veto(row,base,hardware,scene):
    def error(r,k):return np.abs(np.fromstring(r[k],sep=' ')[:3]-target[scene][k]).max()
    return [k for k in target[scene] if error(row,k)>32>=min(error(base,k),error(hardware,k))]
def review(scene,confirm):
    rows=load(scene)
    if confirm:
        for k,v in load('direct_confirmation' if scene=='direct' else 'confirmation').items():rows[k].update(v)
    print(scene,'96 diagnostic' if confirm else 'primary')
    accepted=[]
    for k,r in rows.items():
        if k=='split':continue
        b=rows['N'+k[1:]];s=rows['S'+k[1:]]
        failures=[fail(r,b,ref) for ref in ('model','cycles')]
        block=veto(r,b,s,scene)
        if not block and not any(failures) and r['power']=='AC':accepted.append(k)
        print(k,'worst tolerance misses',*[max(z.items(),key=lambda pair:pair[1],default=None) for z in failures],'veto',block)
    print('within paired checks',accepted)
    for life in (None,64,3600):
        def cost(r):return float(r['mean'])+float(r['compile'])/(life or np.inf)
        active=[r for r in rows.values() if r.get('power')=='AC']
        for ref in ('model','cycles'):
            for name,limit in f.tiers(ref):
                q=[r for r in active if f.worst(r,ref,limit)<=1]
                print('tier',life,ref,name,[(r['mode'],round(cost(r),2),round(1000/cost(r),2)) for r in sorted(q,key=cost)[:3]])
                if name in (1,'working'):
                    print('best by budget',[(budget,min(((round(f.worst(r,ref,limit),4),r['mode']) for r in active if cost(r)<=budget),default=None)) for budget in (40,160,800)])
def compact(scene):
    print('| Method | Frame ms (FPS) | GPU ms | Shadow calls M | Material M | Warm Cycles spatial / motion |')
    print('|---|---:|---:|---:|---:|---:|')
    for k,r in load(scene).items():
        if r.get('power')!='AC':continue
        def v(x):return float(r[x])
        calls=f"{(v('rays0')+v('rays1'))/2e6:.1f}" if r.get('rays0') else '—'
        materials=f"{v('material')/1e6:.1f}" if r.get('material') else '—'
        print(f"| {k} | {v('mean'):.2f} ({v('fps'):.2f}) | {v('gpu'):.2f} | {calls} | {materials} | {v('cycles_warm'):.2f} / {v('cycles_warmMotion'):.2f} |")
def frontier(scene,confirm):
    # Keep vintages separate. The older sources collided in several letters
    # with the new ablation, and old clocks were taken on different supplies.
    import contour_review as prior
    earlier={}
    for prefix in (() if scene=='direct' else ('domain','contour')):
        group=prior.read(prefix+'_'+scene)
        if confirm:
            for k,v in prior.read(prefix+'_confirmation').items():
                if k in group:group[k].update(v)
        for k,r in group.items():r['label']=prefix+'.'+k
        earlier.update(group)
    current=load(scene)
    if confirm:
        for k,v in load('direct_confirmation' if scene=='direct' else 'confirmation').items():current[k].update(v)
    for k,r in current.items():r['label']=k
    families=[('past hardware',earlier,'SAFGIRU'),('past compiler',earlier,'PDBMTOCLNZW'),
              ('paired hardware',current,'Sag'),('pooled',current,'UVFD'),('opening',current,'N'),
              ('new compiler',current,'PQHBAEW')]
    for life in (None,64,3600):
        def cost(r):return float(r['mean'])+float(r['compile'])/(life or np.inf)
        def clock(r):
            q=cost(r)
            return f"{r['label']} {q:.2f} ms {1000/q:.2f} FPS"
        for ref in ('model','cycles'):
            for name,rows,keys in families:
                if not rows:continue
                eligible=[r for k,r in rows.items() if k[0] in keys and r['power']=='AC']
                for tier,limits in f.tiers(ref):
                    passing=[r for r in eligible if f.worst(r,ref,limits)<=1]
                    winner=clock(min(passing,key=cost)) if passing else 'none'
                    print(scene,life,ref,tier,name,winner)
                    if tier in (1,'working'):
                        for budget in (40,160,800):
                            affordable=[r for r in eligible if cost(r)<=budget]
                            if affordable:
                                r=min(affordable,key=lambda r:f.worst(r,ref,limits))
                                print(scene,life,ref,budget,name,clock(r),round(f.worst(r,ref,limits),5))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--scene',choices=['town','second','direct'])
    p.add_argument('--confirm',action='store_true')
    p.add_argument('--compact',action='store_true')
    p.add_argument('--frontier',action='store_true',help='aggregate tiers only. Check local vetoes separately')
    a=p.parse_args()
    for s in ([a.scene] if a.scene else ['town','second','direct']):
        if a.frontier:frontier(s,s!="town" and a.confirm)
        elif a.compact:compact(s)
        else:review(s,s!='town' and a.confirm)
