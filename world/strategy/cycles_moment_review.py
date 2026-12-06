"""Review the compact, paired native totals without a Blender install."""
import argparse, csv, math
from pathlib import Path
here=Path(__file__).resolve().parent
def need(test,msg):
    if not test:raise ValueError(msg)
def read(path):
    with path.open() as f:items=list(csv.DictReader(f))
    out={i.pop('mode'):i for i in items}
    need(len(out)==len(items),'duplicate modes')
    return out
def frontier(rows):
    groups={'stock':['stock'],'previous':['spatial'],'ordinary':['stock','forward'],
            'integrals':['pick','arc','halfarc','polynomial','learn','redraw','sobol','whole','sum','fast','total','safe']}
    for tier in range(1,5):
        best={}
        for group,methods in groups.items():
            eligible=[(float(t['ms']),key) for key,t in rows.items() if t.get('run1')
                and key.split('-')[0] in methods and int(rows['image-'+key]['tier'])>=tier]
            if eligible:
                ms,key=min(eligible);best[group]=f'{key} {ms:.1f} ms {1000/ms:.2f} FPS'
        print('simultaneous ceiling',tier,best or 'none')
def review(scene,d,partial):
    rows=read(d/f'cycles_moment_{scene}.csv')
    lamp=rows['branch']
    old=rows['defaultbranch']
    need(int(lamp['sphere'])>0 and int(old['disk'])>0 and
         old['linearPair']==rows['diskbranch']['linearPair'],'lamp routing')
    need(all(int(rows[k]['outsideTolerance'])==0 for k in ('branch','diskbranch','defaultbranch')),'units')
    need(float(rows['complement']['linearPeak'])<.001 and float(rows['complement']['linearRMS'])<1e-5,'signed identity')
    need(int(rows['checkpdf-1']['skipBothOrWrong'])==0,'tree disagreement')
    print(scene)
    print('level route           ms    fps stock/route    p95    RSS   RMS motion crop   linear  neg(px)  shadow(M)  closest(M)   maxΔ')
    for level in ('1','8','adaptive','32'):
        prefix=f'-{level}'
        paid={k[:-len(prefix)]:v for k,v in rows.items() if k.endswith(prefix) and v.get('run1')}
        if not partial:
            need(all(k in paid for k in ('stock','spatial','forward','angular','arc')),level)
        for k,t in paid.items():
            need(rows['source-'+k]['packet']==rows['source-stock']['packet'],'different packet')
            need(int(t['poses'])==(8 if level in ('1','8') else 4),'clock count')
            ms=float(t['ms'])
            need(math.isclose(ms*float(t['fps']),1000.,rel_tol=1.e-8),'rate drift')
            line=f"{level:8} {k:12} {ms:6.1f} {1000/ms:5.2f} {float(paid['stock']['ms'])/ms:6.3f} {float(t['p95']):7.1f} {int(float(t['rssMB'])):5}"
            if partial and 'image-'+k+prefix not in rows:
                print(line);continue
            v=rows['image-'+k+prefix]
            need(v['overlayBVH']==t['overlayBVH'] and v['specialized'],'missing paired source')
            need(bool(int(v['adaptiveEvidence']))==(level=='adaptive'),'adaptive evidence')
            print(line+f" {float(v['spatial']):5.2f} {float(v['motion']):5.2f} {float(v['crop']):5.2f} {float(v['fullLinear']):8.4g} {int(v['negative']):8} {float(v['shadowThreads'])/1e6:9.2f} {float(v['closestThreads'])/1e6:11.2f} {int(float(v['displayPeak'])):5}")
            if k=='forward':
                original=rows['image-stock'+prefix]
                print('  forward/stock light threads',v['forwardThreads'],original['forwardThreads'],'linear peak',v['linearPeak'])
    if partial:return
    for k in ('terminal-count','terminal-repeat'):
        t=rows[k]
        need(int(t['culled'])>0 and not(int(t['lamp0']) or int(t['lamp1'])),'possible forward emission loss')
        print(k,t['culled'],'proposals, stock minus candidate',t['difference'])
    for level in ('8','adaptive','32'):
        t=rows['image-forward-'+level]
        if float(t['linearPeak'])>.001 or float(t['linearRMS'])>1.e-5:
            need('terminal-site-'+level in rows,'missing paired discrepancy investigation')
    frontier(rows)
    for k in ('admission-8','sign-8','learncount-8','split','shape-crop'):
        print(k,{a:b for a,b in rows[k].items() if b and a not in ('linearPair','specialized')})
    for k,t in read(here/f'component_{scene}.csv').items():
        v=rows['native-'+k]
        need(t['pairRGB']==v['pairRGB'],'native replay')
        print('prior native',k,round(float(t['ms']),2),round(float(t['fps']),2),v['spatial'],v['motion'])
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--tables',type=Path,default=here)
    p.add_argument('--partial',action='store_true')
    p.add_argument('--scene',choices=['first','second'])
    a=p.parse_args()
    for scene in ([a.scene] if a.scene else ['first','second']):review(scene,a.tables,a.partial)
