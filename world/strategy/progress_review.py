"""Review paired costs, aggregate omissions and unresolved equivalence."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import csv
here=Path(__file__).parent
external=dict(town='8.31/120.35 703.14/1.42',second='10.23/97.78 960.02/1.04',
              first='9.43/106.08 832.47/1.20',sponza='9.18/108.99 1414.66/0.71')
def table(path):
    with path.open() as f:return {r.pop('mode'):r for r in csv.DictReader(f)}
def pair(v):return f'{v:.2f}/{1000/v:.2f}'
def report(path):
    rows=table(path)
    scene=next(iter(rows.values()))['scene']
    print(scene,'ms/FPS. Prior Godot point and Cycles8',external[scene],'different optics or endpoints.')
    print('No quality match follows. N/current, S/current, F/current, reset/current on exact source when measured. 64 and 3600 frames include setup.')
    for k,r in rows.items():
        if not r.get('mean'):continue
        v=float(r['mean']);setup=float(r['pre'])
        ratios=[]
        for other in ('N64','S64','F64',k.lower()):
            q=rows.get(other,{})
            ratios.append(round(float(q['mean'])/v,3) if q.get('mean') and (other!=k.lower() or q['build']==r['build']) else '-')
        print(k,pair(v),*ratios,pair(v+setup/64),pair(v+setup/3600))
    if 'H64' in rows and 'P64' in rows and all(rows[k].get('mean') for k in ('H64','P64')):
        print('guarded speed relative to P',round(float(rows['P64']['mean'])/float(rows['H64']['mean']),4))
        q=rows['H64']
        if 'spacePeak' in q:
            print('whole Kitchen changes',q['changed'],'peak',q['spacePeak'],'motion',q['motionPeak'])
            print('prior, guarded, CPU pooled and two halves per state',q['motionRGB'])
    for k,r in rows.items():
        if r.get('cycles_spatial'):
            print('early Cycles RGB spatial/motion',k,r['cycles_spatial'],r['cycles_motion'],'peak vs N',r.get('peak'))
    if scene in ('town','second') and rows.get('N64',{}).get('cycles_spatial'):
        from collective_review import status,veto
        ordinary=table(here/('policy_'+scene+'.csv'))['S64']
        if rows.get('S64',{}).get('build')!=ordinary['build']:
            raise ValueError('review the previous hardware sites before comparison')
        for k,r in rows.items():
            if r.get('opening'):
                q=list(map(int,r.get('pairRGB','').split()))
                if len(q)==15:
                    error=lambda i:max(abs(q[i+j]-q[6+j]) for j in range(3))
                    print(k,'direct ablation vs',r['paired'],'selected error before/after',error(0),error(3),
                          'large veto' if error(0)<=32<error(3) else 'check smaller losses')
                print(k,'vs N model/physical' ,status(r,rows['N64'],'model'),
                      status(r,rows['N64'],'cycles'),'large local veto',veto(r,rows['N64'],ordinary,scene))
    for suffix in ('screen','edits','queries','audit'):
        q=path.with_name(path.stem+'_'+suffix+'.csv')
        if not q.exists():continue
        data=table(q)
        if suffix=='screen':
            for k,r in data.items():print('early Cycles RGB spatial/motion',k,r['spatial'],r['motion'],'peak vs N',r.get('peak'))
            continue
        if suffix=='edits':
            for k,r in data.items():print('dynamic',k,pair(float(r['mean'])),'peak vs 36 / reset',r['NPeak'],r.get('coldPeak','-'))
            continue
        for k in dict.fromkeys(z.split('-')[0] for z in data):
            t={}
            for n,r in data.items():
                if not n.startswith(k+'-'):continue
                for key,x in r.items():t[key]=t.get(key,0)+int(x or 0)
            if suffix=='queries':
                print('actual hardware intersections',k,t['queried'])
                continue
            bad={n:x for n,x in t.items() if n.startswith('false') and x}
            print('audit',k,'raw nominal, bit or proof conflicts',bad or 0,{n:t[n] for n in ('darkExtra','clearExtra','bitSites','proofSites','proofMoment','newMoment','lostComplete','integratedResidual','positiveWithoutHit') if t.get(n)})
def guards(path):
    data=table(path.with_name(path.stem+'_audit.csv'))
    print(path.name,'Untimed Kitchen direct audit. Point Godot has no matched operation. Raw signs are diagnostic probes.')
    for k in dict.fromkeys(s.split('-')[0] for s in data):
        rows=[r for n,r in data.items() if n.startswith(k+'-')]
        print(k,len(rows),{j:sum(int(r[j] or 0) for r in rows) for j in rows[0]})
if __name__=='__main__':
    for s in sys.argv[1:] or [*external,here/'progress_response.csv',here/'progress_stress.csv',here/'progress_repair_clock.csv']:
        p=here/('progress_'+s+'.csv') if s in external else Path(s)
        if p.exists():report(p)
    checks=here/"progress_guard.csv"
    if not sys.argv[1:]:
        for checks in (checks,here/"progress_repair.csv"):
            if checks.exists():guards(checks)
