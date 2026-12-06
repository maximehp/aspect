"""Review charged rates and unresolved image checks without launching Blender."""
import argparse,math
from pathlib import Path
from cycles_moment_review import read,need
here=Path(__file__).resolve().parent

def review(scene,root,partial):
    rows=read(root/f'hostexec_{scene}.csv')
    prior=read(here/f'cycles_moment_{scene}.csv')
    need(rows['source-stock']['source']==prior['source-stock']['source'],'stock drift')
    print(scene,'Complete through linear film. Ratios above one favor the route.')
    print('8 includes source-switch startup stalls. Check the immediate repeats and after-first separately.')
    print('                 ms   FPS   stock Forward   p95   RSS   after  FPS  vsStock vsFwd   spatial motion crop surf shadow tier Δpeak')
    for level in ['1','8','adaptive','32']:
        paid={k.split('-')[0]:r for k,r in rows.items() if r.get('run1') and k.endswith('-'+level)}
        if not paid and partial:continue
        old=prior['spatial-'+level]
        print(level,'previous Spatial',round(float(old['ms']),2),'ms',round(float(old['fps']),2),'FPS')
        if not partial:need({'stock','forward'}<=set(paid),'missing control')
        for k,t in sorted(paid.items(),key=lambda x:float(x[1]['ms'])):
            need(rows['source-'+k]['packet']==prior['source-stock']['packet'],'packet drift')
            ms=float(t['ms'])
            need(math.isclose(ms*float(t['fps']),1000,rel_tol=1.e-8),'FPS drift')
            if not partial:need(int(t['poses'])==(8 if level in ('8','1') else 4),'timing order')
            a,b=(float(paid.get(i,{'ms':'nan'})['ms'])/ms for i in ('stock','forward'))
            line=f"{k:12} {ms:6.1f} {1000/ms:5.2f} {a:7.3f} {b:7.3f} {float(t['p95']):6.1f} {float(t['rssMB']):5.0f}"
            after=float(t['afterFirst'])
            x,y=(float(paid.get(i,{'afterFirst':'nan'})['afterFirst'])/after for i in ('stock','forward'))
            line+=f" {after:7.2f} {1000/after:5.2f} {x:6.3f} {y:6.3f}"
            r=rows.get(f'image-{k}-{level}')
            if partial and not r:print(line);continue
            need(r['overlayBVH']==t['overlayBVH'] and r['specialized'],'image source')
            need(bool(int(r['adaptiveEvidence']))==(level=='adaptive'),'adaptive work')
            print(line+''.join(f' {float(r[v]):6.2f}' for v in ('spatial','motion','crop','surfaceMs','shadowMs'))+
                  f" {r['tier']:>4} {float(r['displayPeak']):5.0f}")
        if partial:continue
        for k in ('stock','forward'):
            r=rows[f'repeat-{k}-{level}']
            print(k,'own repeat peak',r['withinPeak'],r['withinDisplayPeak'])
    for k,r in rows.items():
        if k.startswith('refresh-'):print(k,round(float(r['ms']),2),'ms',round(float(r['fps']),2),'FPS, pilot process',round(float(r['pilotProcess']),1),'ms')
    if not partial:
        print('Primed common families only. A shared ceiling cannot establish equal accuracy.')
        keys={}
        for k,run in rows.items():
            if not k.startswith('refresh-'):continue
            name=k[len('refresh-'):]
            need(int(run['poses'])==8 and math.isclose(1000,float(run['ms'])*float(run['fps'])),'refresh')
            for level in ('1','8','adaptive','32'):
                opt=name+'-'+level
                t=run if level=='8' else rows[opt]
                result=rows['image-'+opt]
                keys[opt]=float(t['ms']),int(result['tier'])
                if float(result['linearPeak'])>.001 or float(result['linearRMS'])>.00001:
                    print('Investigate against stock',opt,result['linearPeak'],result['linearRMS'],
                          'display peak',result['displayPeak'])
        for tier in range(1,5):
            for names in ({'stock'},{'forward'},{'fused'},None):
                eligible=[(ms,k) for k,(ms,q) in keys.items() if q>=tier and
                          (names is None or k.split('-')[0] in names)]
                label='/'.join(names) if names else 'any'
                if not eligible:print(tier,label,'no pass');continue
                ms,k=min(eligible)
                print(tier,label,k,round(ms,2),'ms',round(1000/ms,2),'FPS')
        for tag in ('local-visible','local-smoke'):
            if tag in rows:print(tag,{k:v for k,v in rows[tag].items() if v})
    for k,r in rows.items():
        if k.startswith('audit-'):
            print(k,{n:v for n,v in r.items() if v and n!='specialized'})
            if r.get('wrong') and int(r['wrong']):print('FAILED omission replay',k)
            if r.get('aboveMicro') and int(r['aboveMicro']):print('FAILED closure replay',k)
    supplement=root/f'hostexec_keys_{scene}.csv'
    if not supplement.exists() or partial:
        print('Supplemental authored dictionary unchecked')
        return
    keys=read(supplement)
    for k in ('stock','forward'):
        need(keys['source-'+k]['source']==rows['source-'+k]['source'],'control changed')
    for k in ('keyidle','keycurve','countkey','traffickey'):
        need(keys['source-'+k]['packet']==rows['source-stock']['packet'],'supplemental packet')
    for a,b in [('keyidle','keycurve'),('countkey','traffickey')]:
        need(keys['source-'+a]['source']==keys['source-'+b]['source'],'different comparison builds')
    for k in ('keyidle','keycurve'):
        t=keys['refresh-'+k];q=keys['image-'+k+'-8']
        need(int(t['poses'])==8 and math.isclose(1000,float(t['ms'])*float(t['fps'])),'supplemental rate')
        print(k,round(float(t['ms']),2),'ms',round(float(t['fps']),2),'FPS, pilot',t['pilotProcess'],
              'spatial, motion, peak vs prior',q['spatial'],q['motion'],q['priorDisplayPeak'])
    counts=keys['audit-countkey-8']
    n,m=int(counts['served']),int(counts['calls'])
    need(0<n<=m,'no checked dictionary activation')
    print('Authored keys served',n,'of',m,'2D calls')
    traffic=keys['audit-traffickey-8']
    print('Scalar reads',int(traffic['stockReads'])+int(traffic['heldReads']),
          'issuing groups',traffic['issueGroups'])
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--tables',type=Path,default=here)
    p.add_argument('--partial',action='store_true')
    p.add_argument('scenes',nargs='*',default=['first','second'])
    a=p.parse_args()
    for scene in a.scenes:review(scene,a.tables,a.partial)
