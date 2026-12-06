"""Screen sampled physical tiers using the same two states as the image pair."""
import argparse,csv
from pathlib import Path
fields='spatial motion worst worstMotion crop cropMotion cropPeak'.split()
tiers={'broad':[15,20,65,85,22,28,255],'working':[9,12,48,60,12,15,192],
       'close':[7,10,40,50,8,10,128],'strict':[6.8,10,40,50,6,8,96]}
def rows(path):
    with path.open(newline='') as f:return list(csv.DictReader(f))
def main():
    t=argparse.ArgumentParser(description=__doc__)
    t.add_argument('scene',choices=['second','town','sponza'])
    t.add_argument('images',type=Path)
    t.add_argument('clocks',type=Path,nargs='+',help='first matching table wins on a repeat')
    a=t.parse_args()
    times={}
    for path in a.clocks:
        for r in rows(path):
            if r['scene']!=a.scene or float(r['radius'])!=1:raise ValueError('different inputs')
            if int(r['n'])<4 or not r['run2']:raise ValueError('two orders required')
            times.setdefault((r['mode'],r['build']),r)
    screen=[]
    for im in rows(a.images):
        k=im['mode']
        if k=='split':continue
        r=times[k,im['build']]
        ms=(float(r['cold'])+float(r['next']))/2
        scores={name:max(float(im[f])/v for f,v in zip(fields,gate)) for name,gate in tiers.items()}
        tier=next((name for name in reversed(tiers) if scores[name]<=1),'none')
        print(k,f'{ms:.2f} ms {1000/ms:.3f} FPS',tier,'working ratio',round(scores['working'],4))
        screen.append((k,ms,scores,r['power']))
    if len({row[3] for row in screen})!=1:raise ValueError('power mismatch')
    for name,letters in [('conventional','Suv9'),('compiled','Oo_wXR2')]:
        group=[r for r in screen if r[0][0] in letters]
        for tier in tiers:
            print(name,tier,min(((round(ms,4),k) for k,ms,z,_ in group if z[tier]<=1),default='empty'))
        for budget in (40,160,800):
            print(name,budget,min(((round(z['working'],6),k) for k,ms,z,_ in group if ms<=budget),default='empty'))
    print('Sampled two-state screens only. Apply both-order, local, model, convergence and perceptual gates separately.')
if __name__=='__main__':main()
