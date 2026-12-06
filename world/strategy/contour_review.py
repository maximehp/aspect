"""Merge refreshed and inherited rows. Audit frozen gates and draw compact plots."""
import sys
sys.dont_write_bytecode=True
import argparse,tempfile,os
import domain_frontier as f,domain_plot
from domain_frontier import csv,here,np,Path,need
f.groups=('SAFGIRU','P','DBMTOC','LNZW')
def read(stem):
    root=Path(os.environ.get('ASPECT_CONTOUR_TABLES',here)) if stem.startswith('contour_') else here
    with (root/(stem+'.csv')).open() as h:return {r['mode']:r for r in csv.DictReader(h)}

def test(scene,confirm):
    current=read('contour_'+scene)
    old=read('domain_'+scene)
    # Keep same-build losses visible. Distinguish elimination, clocks
    # and break-even on compilation, including when the sign reverses.
    for dst in ['N16','N64','N256','Z16','Z64','Z256','L64','W64']:
        b=current[dst]
        for src in (('G' if dst[0]=='Z' else 'S')+dst[1:],'T'+dst[1:]):
            a=current[src]
            if a['power']!=b['power'] or a['power']!='AC':continue
            saves=float(a['mean'])-float(b['mean'])
            extra=float(b['compile'])-float(a['compile'])
            calls=lambda r:sum(int(r[q]) for q in ('rays0','rays1'))
            print(scene,src,'→',dst,'fewer calls %',round(100*(1-calls(b)/calls(a)),2),
                  'clock ratios frame/run1/run2',*[round(float(a[q])/float(b[q]),3) for q in ('mean','run1','run2')],
                  'compile delta ms',round(extra,2),'long-life crossover frames',round(max(0,extra)/saves,1) if saves>0 else 'none')
    for k,r in current.items():
        if k in old and not confirm:
            names=[q+'_'+m for q in ('model','cycles') for m in f.metrics]
            e=max(abs(float(r[n])-float(old[k][n])) for n in names)
            print('refresh',scene,k,'new / old time',round(float(r['mean'])/float(old[k]['mean']),4) if k!='split' else '-', 'score max drift',e,'rays match',all(old[k][q]==r[q] for q in ('rays0','rays1')))
        if k=='split':continue
        for key in ('hard1','hard2'):
            def delta(row):
                v=np.fromstring(row[key],sep=' ')
                target=np.array([44,47,15]) if key=='hard1' and scene=='town' else v[3:]
                return np.abs(v[:3]-target)
            base=current['S'+k[1:]]
            if max(delta(r))>32>=max(delta(base)):print('BLOCK',scene,k,key,r[key],base[key])
    if confirm:
        for rows,prefix in [(current,'contour'),(old,'domain')]:
            for k,v in read(prefix+'_confirmation').items():
                if k in rows:rows[k].update(v)
    for k,r in old.items():r['vintage']='earlier build'
    for k,r in current.items():r['vintage']='refreshed'
    return list((old|current).values())

def plot(rows,out):
    domain_plot.palette=dict(S='#3acea9',A='#68bafb',C='#ef8cd3',T='#f3f5f8',G='#f1b071',N='#f6e65d',Z='#ff726d')
    with tempfile.TemporaryDirectory() as d:
        table=Path(d)/'joint.csv'
        with table.open('w') as h:
            w=csv.DictWriter(h,fieldnames=sorted(set().union(*(r.keys() for r in rows))))
            w.writeheader();w.writerows(rows)
        domain_plot.plot([table],out/'contour-curves.png',note='Log axes. Adaptive spiral and tiled adaptive at 16 and 256 reuse earlier runs. Thresholds measure sampled error. See report for local defects.')
        html=out/'contour-frontier.html'
        domain_plot.viewer([table],html)
        s=html.read_text().replace("'New domains'","'Prior domains','Exposed contours'").replace("'#b4a6ff'","'#b4a6ff','#ffe777'")
        s=s.replace('Each point comes from two runs.', 'Each point comes from two runs. Earlier controls reuse matched settings on a prior build. The report covers additional hard sites, uncertainty and the limits of the comparison.')
        html.write_text(s.replace('${p.id} · ${data.labels','${p.id} · ${r.vintage} · ${data.labels'))

def compact(scene):
    rows=read('contour_'+scene)
    print('| Route | Frame ms (FPS) | GPU ms | Calls M | Compile ms | Metal MB | Warm Cycles RGB / change |')
    print('|---|---:|---:|---:|---:|---:|---:|')
    for key in 'S64 T64 A64 C64 G64 L64 N64 Z64 W64'.split():
        r=rows[key]
        def v(q):return float(r[q])
        calls=(v('rays0')+v('rays1'))/2e6
        print(f"| {key} | {v('mean'):.2f} ({v('fps'):.2f}) | {v('gpu'):.2f} | {calls:.1f} | {v('compile'):.1f} | {v('metal'):.1f} | {v('cycles_warm'):.2f} / {v('cycles_warmMotion'):.2f} |")

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path)
    p.add_argument('--compact',action='store_true')
    p.add_argument('--scene',choices=['town','second'])
    p.add_argument('--confirm',action='store_true')
    a=p.parse_args()
    if a.compact:
        for scene in ([a.scene] if a.scene else ['town','second']):compact(scene)
        return
    rows=sum((test(scene,a.confirm and scene=='second') for scene in ([a.scene] if a.scene else ['town','second'])),[])
    if a.out:
        need(not a.scene and not a.confirm,'plot both frozen packets')
        plot(rows,a.out)
    for life in (0,64,3600):
        print('compile lifetime',life or 'already compiled')
        def charge(r):
            if r['mode']=='split':return r
            ms=float(r['mean'])+(float(r['compile'])/life if life else 0)
            return dict(r,mean=ms,fps=1000/ms)
        f.compare(list(map(charge,rows)))
if __name__=='__main__':main()
