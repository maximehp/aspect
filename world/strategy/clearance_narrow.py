"""Post hoc diagnostic. Ask for a first truly open seed, then test other openings."""
from clearance_run import *
import clearance_verify as verify

def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=('town','second'))
    p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    a=p.parse_args()
    M.setup(d,a.scene,['N64'],a.src)
    frames=run.load(d/'track.json')
    run.put(d/'pair.json',[frames[i] for i in (0,6)])
    k='n_seek' if a.scene=='town' else 'seek'
    e=d/'engine'
    patch(e,k)
    run.MODES[k]=flags(64,k)
    verify.install(e)
    f=lambda x,y:M.edit(e,'domain.metal',x,y)
    src=(e/'domain.metal').read_text()
    walk=src[src.index('inline ClearCert clearExcept('):src.index('inline ClearCert clearTrace(')]
    walk=walk.replace('clearExcept(', 'clearFull(float3 other,')
    for name in ('face','exact'):
        walk=walk.replace(f'clearKeep(c,{name});','{if(clearGap('+name+',other)<=0)return c;}')
    f('inline void clearAudit(',walk+'inline void clearAudit(')
    f('clearAudit(instance_acceleration_structure scene,','clearAudit(device const uint *atlas,instance_acceleration_structure scene,')
    f('clearAudit(scene,a,light','clearAudit(g.atlas,scene,a,light')
    f('uint lit=0,found=0;','float3 opens[4]; uint lit=0,found=0;')
    f('lit+=actual;', 'if(actual&&lit<4)opens[lit]=v;lit+=actual;')
    f('clearBin(a,24+', (M.here/'clearance_narrow.metal').read_text()+'\n    clearBin(a,24+')
    _,raw=pair(d,e,k,'narrow')
    verify.report(a.scene,k,raw)
if __name__=='__main__':sys.exit(scratch.managed(main))
