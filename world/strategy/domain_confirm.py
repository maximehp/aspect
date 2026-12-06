"""Separate higher-sample diagnosis after Kitchen missed every frozen physical gate.

Recheck every method. Only the full images change reference. Keep the original
512-path crop, timing, model and frozen ranking unchanged. These outcomes are
diagnostic and cannot retroactively pass the registered comparison.
"""
import sys
sys.dont_write_bytecode=True
from domain_frontier import (csv,Path,run,need,np,sf,finite,setup,capture,comparison,
    scratch,log,subprocess,os,metrics,tiers,worst,groups)
import argparse

def reference(d,poses):
    ref=finite.common.ref
    src=ref.adapter().replace("l.location=source['position']",
                              "l.location=source['position'];l.data.shadow_soft_size=source['radius']")
    src=src.replace('for i in a.indices:\n','c.max_bounces=0\nfor i in a.indices:\n')
    need('l.data.shadow_soft_size=source' in src and 'c.max_bounces=0' in src,'direct adapter')
    p=d/'confirm.py';p.write_text(src)
    seeds=(5971,6047)
    cmd=[os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),
         '-b','--factory-startup','--python-exit-code','1','-P',p,'--',d/'sphere',d/'raw',
         '--indices',*map(str,poses),'--samples','48','--seeds',*map(str,seeds)]
    with finite.tempfile.TemporaryFile('w+t') as f:
        if subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT).returncode:
            f.seek(0);raise RuntimeError(f.read()[-3000:])
    result={}
    for i in poses:
        a,b=[np.load(d/f'raw/{i}-{seed}.npy',mmap_mode='r') for seed in seeds]
        result[i]=np.stack([ref.display(z) for z in ((a+b)*.5,a,b)]).astype('f4')
    return result

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('frozen',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    need(a.output.resolve()!=a.frozen.resolve(),'keep frozen outcomes')
    rows={r['mode']:r for r in csv.DictReader(a.frozen.open())}
    modes=[k for k in rows if k!='split']
    track,_=setup(d,'second',modes)
    need(all(r['scene']=='second' and r['build']==comparison.fingerprint(run.files(d/'engine'))
             for r in rows.values()),'Kitchen or engine drift')
    score(d,rows,track,a.output)

def score(d,rows,track,output,stores=None):
    modes=[k for k in rows if k!='split']
    pairs=(track[:2],track[-2:])
    poses=pairs[0]+pairs[1]
    refs=reference(d,poses)
    log('96-path full independent references ready')
    for k in rows:
        if k!='split':store=stores[k] if stores is not None else capture(d,k,track,poses)
        errors=[]
        for pair in pairs:
            def diff(i):
                ref,first,second=refs[i]
                return .5*(first-second) if k=='split' else sf.image(store[i])-ref
            errors.extend(sf.score(*[diff(i) for i in pair]))
        for metric,e in zip(metrics[:8],errors):rows[k]['cycles_'+metric]=round(e,6)
        log(k,*np.round(errors,3))
    names=['mode']+['cycles_'+k for k in metrics[:8]]
    with output.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=names,extrasaction='ignore',lineterminator='\n')
        w.writeheader();w.writerows(rows.values())
    for tier,limit in tiers('cycles'):
        for g in groups:
            passed=sorted((float(rows[k]['mean']),k) for k in modes if k[0] in g
                           and rows[k]['power']=='AC' and worst(rows[k],'cycles',limit)<=1)
            log('diagnostic',tier,g,passed)
if __name__=='__main__':sys.exit(scratch.managed(main))
