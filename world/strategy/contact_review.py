"""Arithmetic and scope checks for the compact external comparison tables."""
import csv,math,sys
from pathlib import Path

here=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
anchors={'first':'9.43 ms / 106.08 FPS','second':'10.23 ms / 97.78 FPS'}
def read(path):
    with path.open() as f: return {r.pop('mode'):r for r in csv.DictReader(f)}
def need(condition,label):
    if not condition:raise ValueError(label)
def show(r):
    t,f=map(float,(r['ms'],r['fps']))
    need(math.isclose(t*f,1000,rel_tol=1e-6),'mean and FPS')
    if r.get('run2'):
        need(math.isclose(t,.5*(float(r['run1'])+float(r['run2'])),rel_tol=1e-6),'pair')
    return f'{t:.2f} ms / {f:.3f} FPS'
def main(scene):
    c=read(here/f'cycles_{scene}.csv')
    h=read(here/f'component_{scene}.csv')
    print(scene,'Godot point',anchors[scene],'different optics')
    print('Native host through texture. First ratio vs ordinary H, second vs previous I.')
    for k in 'HNIEFU':
        r=h[k]
        need(r['packet']==c['source-stock']['packet'],'scene')
        print(k,show(r),*[round(float(h[b]['ms'])/float(r['ms']),3) for b in 'HI'],
              'physical RMS',r['spatial'],r['motion'],'display peak vs H',r['peak'])
        if k in 'IEFU':print('  nominal disputes',r['falseOpen'],r['falseDark'])
    print('Established Cycles through linear film. Ratio = unchanged stock / variant. Physical anchor shares host integrator.')
    for n in ('1','8','adaptive','32'):
        for k in ['stock','simd','group','shift','spatial']+(['ordinary','harvest','rawslot'] if n=='8' else []):
            r=c[k+'-'+n];i=c['image-'+k+'-'+n]
            need(int(r['poses'])==(8 if n in ('1','8') else 4),'orders')
            need(i['overlayBVH']==r['overlayBVH'] and i['specialized'],'profile and clock source')
            ratio=float(c['stock-'+n]['ms'])/float(r['ms'])
            print(k,n,show(r),round(ratio,3),'shadow ms',i['shadowMs'],'physical RMS',i['spatial'],i['motion'],
                  'peak vs stock',i['displayPeak'])
    for k in ('audit','groupaudit','shiftaudit','spatialaudit'):
        for n in ('1','8','32'):
            r=c[f'check-{k}-{n}']
            need(int(r['total'])==int(r['shadowThreads']) and 0<int(r['reused'])<=int(r['total']),'audit')
            print(k,n,'predicted %',round(100*int(r['reused'])/int(r['total']),3),'wrong',r['wrong'])
    for key in ('truth-0','truth-1','spatialtruth-0','spatialtruth-1'):
        r=c[key]
        print(key,*[k+' '+r[k] for k in ('records','packetMissing','wrongHardware','wrongGeometry')])
    if scene=='first':print('cutout changed pixels',c['cutout-shift']['changed'])
if __name__=='__main__':
    for scene in anchors:main(scene)
