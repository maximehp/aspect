"""Paired clocks and image checks for consumer-directed admission."""
from reach_compile import *
def flags(n,k):
    return M.domain_law.options(-1 if k=='H' else 36,n)+' --no-reflect --no-glass'
def frames(d,name,variants,n):
    for k in variants:
        root=d/k;shutil.copytree(d/'engine',root)
        patch(root,k)
        if 'c' in k or 'g' in k:M.cached_build(['sh',root/'build.sh'],check=True)
    rows={k:[] for k in variants}
    for cycle,order in enumerate((variants,variants[::-1])):
        for k in order:
            run.MODES[k]=flags(n,k);path=d/(k+str(cycle));c={}
            q=run.invoke(d/k/'world',d/'sphere',k,8,0,path,frames=d/'track.json',counters=c)
            need(all('AC Power' in i.splitlines()[0] for i in q['power']),'power')
            times=run.read(path/'frames.csv')
            dt=np.diff([float(times[0]['begin_us'])]+[float(r['done_us']) for r in times])/1000
            rows[k].append((dt,[q['gpu'],q['update'],q['launch_first'],q['metal']/1e6,q['rss']/1e6,c.get('domain_compile_us',0)/1e3]))
            log('pass',name,cycle,k,q['mean'])
    for k,((a,c),(b,g)) in rows.items():
        t=np.r_[a,b]
        log('times',name,k,*np.round([t.mean(),1000/t.mean(),*np.percentile(t,[50,95]),a.mean(),b.mean(),*np.mean([c,g],0)],5))
def images(d,name,variants,n):
    sm='H';run.MODES[sm]=flags(256,sm)
    truth=run.invoke(d/'engine/world',d/'sphere',sm,2,0,d/'truth',[0,1],frames=d/'pair.json')
    for k in variants:
        root=d/k;shutil.copytree(d/'engine',root);patch(root,k)
        run.MODES[k]=flags(n,k)
        y=run.invoke(root/'world',d/'sphere',k,2,0,d/(k+'im'),[0,1],frames=d/'pair.json')
        q=np.stack([y[i] for i in [0,1]]).astype('f4')
        t=np.stack([truth[i] for i in [0,1]]).astype('f4')
        err=(q-t)**2
        if k=='o':base=q;original=err
        v=abs(q-base).max(3);m=v>0
        rms=lambda e:round(float(np.sqrt(e.mean())),5)
        log('error',name,k,rms(err),rms(np.diff(q-t,axis=0)**2),v.max(),m.sum(),int((v>32).sum()))
        if m.any():
            log('changed',rms(original[m]),rms(err[m]),int((err.sum(3)>original.sum(3))[m].sum()))
            for j in range(2):
                i,h=np.unravel_index(v[j].argmax(),v[j].shape);z=(j,i,h)
                log('peak',j,h,i,base[z],q[z],t[z])
def main(d):
    p=argparse.ArgumentParser();p.add_argument('scene',choices=('town','second'));p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    p.add_argument('--variants',nargs='+',default=['H','o','j','s','p','pu']);p.add_argument('--images',action='store_true');p.add_argument('--sites',type=int,default=64)
    a=p.parse_args();M.setup(d,a.scene,['N64'],a.src)
    f=run.load(d/'track.json');run.put(d/'pair.json',[f[0],f[6]])
    (images if a.images else frames)(d,a.scene,a.variants,a.sites)
if __name__=='__main__':sys.exit(scratch.managed(main))
