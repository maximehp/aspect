"""Read the compact comparison. Quantities are per conditional queue in milliseconds."""
import csv,sys
from pathlib import Path

def rows(path):
    with path.open() as f:
        for r in csv.DictReader(f):
            yield {k:v if k in ('scene','family','ref','mode') else float(v) for k,v in r.items()}
def best(group):
    return min(group,key=lambda r:r['ms'],default=None)
def name(row):
    return '-' if row is None else '%s %.4f'%(row['mode'],row['ms'])
def eligible(r):
    return not (r['negative'] or r['added'] or r['lost'])
def diagnostic(r):
    return r['mode'] in ('Coarse','Closed','Contour','Fine','Fan42_0')
def dominates(r,s):
    return r['ms']<s['ms'] and all(r[k]<=s[k] for k in ('rms','peak','rms1','peak1','rms2','peak2','negative','lost','added'))
if __name__=='__main__':
    data=list(rows(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('fair.csv')))
    for scene,family,ref in sorted({(r['scene'],r['family'],r['ref']) for r in data}):
        group=[r for r in data if (r['scene'],r['family'],r['ref'])==(scene,family,ref)]
        print(scene,family,ref)
        for rms,peak in [(.003,.05),(.001,.015),(.0003,.005),(.0001,.002),(.00003,.0005)]:
            win=best(r for r in group if eligible(r) and not diagnostic(r) and r['rms']<=rms and r['peak']<=peak)
            print(rms,name(win))
        for target in ('Trig64','Hardware4096','Full1024','N64','Band64'):
            s=next((r for r in group if r['mode']==target),None)
            if s:print('beats',target,name(best(r for r in group if not diagnostic(r) and dominates(r,s))))
