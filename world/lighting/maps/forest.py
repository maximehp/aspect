"""Separate high-geometry diagnostic. No quiet-host or cross-study timing claim."""
import argparse,hashlib,json,sys
from pathlib import Path
sys.dont_write_bytecode=True
import study as s

def main():
    p=argparse.ArgumentParser()
    p.add_argument('scene',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--engine',type=Path,default=s.world/'engine')
    p.add_argument('--draws',type=Path)
    p.add_argument('--spp',type=int,default=4)
    p.add_argument('--stage',type=Path,help='temporary stores only when waiting for reference')
    p.add_argument('--score-only',action='store_true')
    a=p.parse_args();s.a=a
    r=s.report=dict(engine=s.source(a.engine),inputs=s.ref.inputs(a.scene),rows={})
    if a.score_only:
        assert a.draws and a.stage
        old=s.ref.load(a.out)
        assert r['inputs']==old['inputs'] and r['engine']==old['engine']
        s.report=r=old
    elif a.stage:a.stage.mkdir()
    refs=None
    if a.draws:
        refs,events=s.ref.codes(a.draws,0,r['inputs'],hashlib.sha256(s.ref.adapter().encode()).hexdigest(),a.spp)
        r['reference']=dict(digest=s.ref.digest(refs),drawGap=s.scores(refs[1],refs[2]),spp=a.spp,
            draws=[{k:e[k] for k in ('frame','seed','spp','raw')} for e in events if 'raw' in e])
    for size in (256,1024):
        for mode in ('raster','trace'):
            flags=f'--reflect --normals --glass --shadow-size {size} '+s.modes[mode]
            name=mode+str(size)
            if a.score_only:
                row=r['rows'][name]
                x=s.np.load(a.stage/(name+'.npy'),mmap_mode='r')
                assert row['flags']==flags and row['rgbSha']==[s.ref.digest(i) for i in x]
            else:
                row=r['rows'][name]=dict(flags=flags)
                row['time']=s.invoke(a.scene,None,flags,16)
                x,_=s.invoke(a.scene,None,flags,2,capture=True)
                row['rgbSha']=[s.ref.digest(i) for i in x]
                if a.stage:s.np.save(a.stage/(name+'.npy'),x)
            if refs is not None:row['physical']=[s.scores(x,v) for v in refs]
            if mode=='raster':base=x
            else:row['raster']=s.scores(x,base)
            print(mode,size,row['time']['mean'],flush=True)
            a.out.write_text(json.dumps(r,indent=1,allow_nan=False)+'\n')
    assert r['engine']==s.source(a.engine)
if __name__=='__main__':main()
