"""CPU-only independent meridian survey over two public native scenes."""
import sys
sys.dont_write_bytecode=True
import domain_scene,finite
from finite import np,run,need,log,Path,subprocess,scratch,argparse

def survey(d,exe,scene,stride,lines,neighbors=False):
    (finite.prepare if scene=='town' else domain_scene.prepare)(d)
    path=d/'sphere'
    s=run.load(path/'scene.json')
    frames=run.load(path/'frames.json')
    v=np.fromfile(path/'vertices.bin','<f4').reshape(-1,8)[:,:3]
    ix=np.fromfile(path/'indices.bin','<u4')
    count=sum(b['count'] for b in s['draws'])//3
    records=[]
    origins={}
    edges={}
    owners=np.repeat([b['object'] for b in s['draws']],[b['count']//3 for b in s['draws']])
    for pose in (0,6):
        f=frames[pose]
        with (d/'input').open('wb') as q:
            np.asarray([f[k] for k in ('eye','forward','right','up','light','light2')]+
                [[l['radius'] for l in f['lights']]+[0]],'f8').tofile(q)
            for b in s['draws']:
                (v[ix[b['first']:b['first']+b['count']]]+np.asarray(f['offsets'][b['object']])).astype('f8').tofile(q)
            if pose==6 and neighbors:
                shifts=np.asarray(f['offsets'])-np.asarray(frames[0]['offsets'])
                for (x,y),(j,o,n) in origins.items():
                    np.array([[x,y,j],o+shifts[owners[j]],n],'f8').tofile(q)
        with (d/'input').open('rb') as q:
            out=subprocess.check_output([exe,str(count),str(stride),str(lines),str(pose),str(int(neighbors))],stdin=q)
        rows=[]
        for line in out.splitlines():
            r=np.fromstring(line.decode(),sep=' ')
            t,lamp,x,y,k=map(int,r[:5])
            tag,j=map(int,r[17:19])
            if k==lines:
                if not t and not tag:origins[x,y]=j,r[19:22],r[22:25]
                edges[t,tag,x,y,lamp]=set(map(int,r[27:]))
            if not tag:rows.append(np.r_[r[:17],r[25:27]])
        a=np.array(rows);records.append(a)
        log(scene,pose,'records',len(a)//2)
    a=np.concatenate(records)
    for n in (lines//4,lines):
        z=a[a[:,4]==n]; p=z[:,14]; mixed=(p>1e-10)&(p<1-1e-10)
        log(scene,n,'total,clear,dark,mixed',len(z),(p>=1-1e-10).sum(),(p<=1e-10).sum(),mixed.sum(),
            'mismatch/checks',z[:,12:14].sum(0))
        m=z[mixed]
        log('mixed candidate,active,nearest,exposed,runs,interior runs percentiles',np.percentile(m[:,5:11],[25,50,75,90,99],axis=0))
        log('mixed overlap,interior,narrow interior <1%,mass <=1/16',m[:,11].sum(),(m[:,10]>0).sum(),(m[:,15]<.01).sum(),(m[:,14]<=1/16).sum())
        if (m[:,17]>0).any():
            u=m[m[:,17]>0]
            z0=u[np.argmax(u[:,18]/u[:,17])]
            log('distinct inner rim pairs quartiles + p90',np.percentile(u[:,17],[25,50,75,90]),
                'multi-pair',int((u[:,17]>1).sum()),'repeated example',z0)
        for k in (1,2,4,8,16):
            ok=m[:,8]<=k
            log('edge budget',k,'mixed covered,all %,unresolved %',ok.sum(),100*(1-(~ok).sum()/len(z)),100*(~ok).mean())
    a,b=a[::2],a[1::2]
    log('coarse uniform → mixed',(((a[:,14]<=1e-10)|(a[:,14]>=1-1e-10))&(b[:,14]>1e-10)&(b[:,14]<1-1e-10)).sum(),
        'coarse <=4 edges → >4',((a[:,8]<=4)&(b[:,8]>4)).sum(),'max mass delta',abs(a[:,14]-b[:,14]).max())

    base={key:v for key,v in edges.items() if key[1]==0}
    log('sphere-cut,other clipped calls',sum(any(-10000000<=e<0 for e in v) for v in base.values()),
        sum(any(e< -10000000 for e in v) for v in base.values()))
    for tag in (0,1,2):
        pair=[]
        for (t,_,x,y,lamp),v in base.items():
            if not v or (tag!=1 and t):continue
            u=edges.get((t if tag==1 else 6,tag,x,y,lamp))
            if u is not None:pair.append((bool(u),v==u,bool(v&u),len(v&u)/len(v|u),len(u-v)))
        if pair:log('persistence',tag,len(pair),'mixed,identical,shared,Jaccard,new edges',np.mean(pair,axis=0))
    return b

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scene',choices=['town','second','both'],default='both')
    p.add_argument('--stride',type=int,default=48)
    p.add_argument('--lines',type=int,default=64)
    p.add_argument('--neighbors',action='store_true')
    a=p.parse_args()
    need(a.stride>0 and a.lines>=4 and not a.lines%4,'stride/lines')
    exe=d/'oracle'
    subprocess.run(['clang++','-std=c++17','-O3',Path(__file__).with_suffix('.cpp'),'-o',exe],check=True)
    for scene in ('town','second') if a.scene=='both' else [a.scene]:
        path=d/scene;path.mkdir()
        survey(path,exe,scene,a.stride,a.lines,a.neighbors)
if __name__=='__main__':sys.exit(scratch.managed(main))
