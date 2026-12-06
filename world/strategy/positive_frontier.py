"""Exploratory two-half cost table. A shared threshold does not prove equivalence."""
import csv,sys
from pathlib import Path

def candidate(name):
    if name=='LaneRawRay':return False
    return name.startswith(('Direct','Subtract','Serial','Group','Disk','Strip','Full','MaskBand',
                            'Frozen','Curve','Quick','Jet','LaneDisk','Lane32','LaneCurve','LaneJet',
                            'LaneTrue','LaneRaw','LaneFast','LanePick'))

def eligible(row,t,strict):
    if strict and any(int(row[k]) for k in ('lost','added','negative')):return False
    return all(float(row['rms'+k])<=t and float(row['peak'+k])<=20*t for k in ('1','2'))

def frontier(rows):
    for t in (.01,.003,.001,.0003,.0001,.00003,.00001,.000003):
        result=[]
        for strict in (False,True):
            for side in (False,True):
                pool=[r for r in rows if candidate(r['mode'])==side and eligible(r,t,strict)]
                if pool:
                    r=min(pool,key=lambda r:float(r['ms']))
                    result.append(f"{r['mode']} {float(r['ms']):.6g}")
                else:result.append('—')
        print(t,*result,sep=' | ')

if __name__=='__main__':
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('positive_operations.csv')
    with path.open() as f:rows=[r for r in csv.DictReader(f) if r.get('ref','Deep')=='Deep']
    for key in sorted(set((r.get('study','generated'),r['scene']) for r in rows)):
        print(*key,'| T | conventional | proposed | conventional with veto | proposed with veto')
        frontier([r for r in rows if (r.get('study','generated'),r['scene'])==key])
