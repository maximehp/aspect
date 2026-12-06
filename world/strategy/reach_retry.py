"""Disjoint point-retry misses by first remaining cause."""
from reach_compile import *
def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=('town','second'));p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    a=p.parse_args()
    M.setup(d,a.scene,['N64'],a.src)
    f=run.load(d/'track.json');run.put(d/'pair.json',[f[0],f[6]])
    patch(d/'engine','pd')
    path=d/'retry.csv'
    census(d,a.scene,path,retry=True)
    from collections import defaultdict
    counts=defaultdict(lambda:np.zeros(4,dtype='int64'))
    for r in csv.DictReader(path.open()):
        if r['reason']!='retry':continue
        m=int(r['overlap'])
        k='launch' if m&1 else 'endpoint' if m&2 else 'predicates' if m&4 else 'numeric' if m&8 else 'walk'
        counts[k]+=[int(r[x]) for x in ['requests','rays','material']]+[int(r['requests']) if int(r['gate'])==0 else 0]
    for k,v in sorted(counts.items()):log('point_failure',a.scene,k,*v)
if __name__=='__main__':sys.exit(scratch.managed(main))
