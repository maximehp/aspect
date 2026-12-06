from common import *
import subprocess,sys
for name in sys.argv[2:] or ['first','second','town_view']:
    p=Path(name); d=json.loads((p/'scene.json').read_text()); frames=json.loads((p/'frames.json').read_text())
    v=np.fromfile(p/'vertices.bin','<f4').reshape(-1,8); i=np.fromfile(p/'indices.bin','<u4').reshape(-1,3)
    a=np.empty((len(i),5),dtype=int); a[:,:3]=i
    for j,b in enumerate(d['draws']): a[b['first']//3:(b['first']+b['count'])//3,3:]=[j,b['object']]
    print(name,'frame hits moving nearestAxialMetres previouslyOccluded',flush=True)
    with subprocess.Popen([sys.argv[1]],stdin=subprocess.PIPE,text=True) as q:
        f=q.stdin; print(len(v),len(i),len(frames[0]['offsets']),file=f)
        np.savetxt(f,v[:,:3],fmt='%.9g'); np.savetxt(f,a,fmt='%d')
        for k in [0,1,31,32,47,48]:
            b=frames[k]; np.savetxt(f,[b[t] for t in ['eye','forward','right','up']]+b['offsets'])
        f.close()
    assert q.returncode==0
