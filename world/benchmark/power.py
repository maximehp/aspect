"""Keep original reverse order. Recheck only runs lacking AC at either endpoint."""
import argparse
from run import (Path,W,tempfile,invoke,inputs,files,sha,need,load,put,MODES)

def on_ac(row):
    return all("from 'AC Power'" in s for s in row['power'])

def main():
    p=argparse.ArgumentParser()
    p.add_argument('scratch',type=Path)
    p.add_argument('clocks',type=Path)
    a=p.parse_args()
    d=a.scratch.resolve()/'build'
    for w in ('first','second'):
        path=a.clocks/(w+'.json')
        data=load(path)
        cfg=data['config']
        scene=W/'assets'/w if w in ('first','second') else a.scratch.resolve()/w
        need(cfg['inputs']==inputs(scene) and cfg['build']==dict(source=files(d),binary=sha(d/'world')),'changed operands')
        rows=data.setdefault('power_check',{})
        for k,r in data['repeat'].items():
            if on_ac(r) or k in rows:
                continue
            need(cfg['flags'][k]==MODES[k],'changed mode')
            print(w,k,flush=True)
            with tempfile.TemporaryDirectory() as t:
                rows[k]=invoke(d/'world',scene,k,cfg['count'],0,Path(t)/'run')
            put(path,data)
if __name__=='__main__':
    main()
