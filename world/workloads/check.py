"""CPU-only packet and sweep invariants, no downloads."""
import json, tempfile
from pathlib import Path
import numpy as np
import garden, sweep

def check():
    base=garden.CASES['base']
    for case,axis in dict(canopy=0,thicket=1,eight=2,many=2,wide=3,stacked=3,one=4,swarm=4).items():
        assert [j for j,(x,y) in enumerate(zip(base,garden.CASES[case])) if x!=y]==[axis]
    for jump in (False,True):
        for n in (1,4,32):
            f=[garden.pose(i,33,24,n,jump) for i in range(16)]
            assert f[0]==garden.pose(0,33,24,4,False)
            for a,b in zip(f,f[1:]):
                assert sum(x!=y for x,y in zip(a['offsets'],b['offsets']))==n
                assert a['eye']!=b['eye'] and a['tint']!=b['tint']
                assert len(a['lights'])==24 and all(x!=y for x,y in zip(a['lights'],b['lights']))
    with tempfile.TemporaryDirectory() as d:
        peaks=[]
        for name in ('wide','base','stacked'):
            p=garden.Packet(Path(d)/name)
            p.installation(garden.CASES[name][3])
            p.finish(2,2,4,False)
            v=np.fromfile(p.path/'vertices.bin','<f4').reshape(-1,8)
            ix=np.fromfile(p.path/'indices.bin','<u4').reshape(-1,3)
            assert np.allclose(np.linalg.norm(v[:,3:6],axis=1),1)
            a,b,c=v[ix,:3].transpose(1,0,2)
            assert np.all((np.cross(b-a,c-a)*v[ix[:,0],3:6]).sum(axis=1)>0)
            assert len(json.loads((p.path/'frames.json').read_text()))==2
            o=sweep.overlap(p.path)
            peaks.append(o['multiple'])
            print(name,o)
        assert peaks[0]<peaks[1]<peaks[2]
    print('packet checks passed')

if __name__=='__main__':
    check()
