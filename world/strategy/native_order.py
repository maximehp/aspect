"""Post-timing verification for the fast ordered Kitchen candidates."""
import sys
sys.dont_write_bytecode=True
import native_host as h

def main(d):
    table=h.Path(sys.argv[1])
    rows={q.pop('mode'):q for q in h.run.read(table)}
    src=h.build(d,h.run.WORLD/'engine')
    digest,_=h.packet(d,'second',None)
    h.need(src==rows['X64']['source'] and digest==rows['X64']['packet'],'source')
    h.compile_truth(d)
    if '--returns' in sys.argv:
        for k in ('H64','I64','A64'):
            h.launch(d,k,9,capture=True)
            a=h.frame(d,0);b=h.frame(d,8)
            diff=abs(a.astype('i2')-b).max(2)
            y,x=h.np.unravel_index(diff.argmax(),diff.shape)
            rows[k].update(returnChanged=int((diff>0).sum()),returnPeak=int(diff.max()),
                           returnSite=f'{x} {y}',returnRGB=f'{a[y,x]} {b[y,x]}')
            for i in range(1,8):(d/f'host-{i}.rgba').unlink()
        frames=d/'sphere/frames.json'
        h.run.put(frames,[h.run.load(frames)[0]]*3)
        h.launch(d,'H64',3,capture=True)
        a=h.frame(d,0)
        for i in (1,2):
            b=h.frame(d,i)
            diff=abs(a.astype('i2')-b).max(2)
            y,x=h.np.unravel_index(diff.argmax(),diff.shape)
            rows[f'H64-repeat{i}']=dict(returnChanged=int((diff>0).sum()),returnPeak=int(diff.max()),
                                         returnSite=f'{x} {y}',returnRGB=f'{a[y,x]} {b[y,x]}')
        h.M.table(table,rows)
        return
    plate=[]
    if len(sys.argv)>2:
        with h.Image.open(sys.argv[2]) as p:
            for i in range(2):
                p.seek(i)
                plate.append(h.np.asarray(p.convert('RGB').crop((264,340,504,580))))
    base=[]
    for k in ('U64','V64','X64','Z64'):
        h.launch(d,k,9,capture=True)
        changed=peak=0
        for i in range(9):
            im=h.frame(d,i)
            if plate and i<2:
                x,y=h.x.box['second']
                diff=abs(im[y:y+240,x:x+240].astype('i2')-plate[i])
                rows[k]['platePeak']=max(int(diff.max()),int(rows[k].get('platePeak') or 0))
            if k=='U64':base.append(im)
            else:
                diff=abs(im.astype('i2')-base[i]).max(2)
                changed+=int((diff>0).sum())
                if diff.max()>peak:
                    y,x=map(int,h.np.unravel_index(diff.argmax(),diff.shape))
                    peak=int(diff.max());rows[k]['orderedSite']=f'{i} {x} {y}'
        rows[k].update(orderedFrames=9,orderedPeak=peak,orderedChanged=changed)
        if k=='U64':continue
        _,_,_,a=h.launch(d,k,2,audit=2)
        rows[k+'-allSites']={name:int(a[:,i].sum()) for i,name in h.stats.items() if i not in (13,14,47)}
        for i in range(2):
            h.need(a[i,63]==a[i,7]+a[i,8],'disputes')
            if not a[i,63]:continue
            p=d/f'disputes-{i}.bin'
            v=h.replay(d,i,p)[9]
            rows[k+f'-dispute{i}']=h.checks(v)
            p.unlink()
        _,_,_,a=h.launch(d,k,9,audit=True)
        rows[k+'-motion']={name:int(a[:,i].sum()) for i,name in h.stats.items()}
    h.M.table(table,rows)

if __name__=='__main__':sys.exit(h.scratch.managed(main))
