"""Frozen direct-light comparison. Optional later controls share only references."""
import sys
sys.dont_write_bytecode=True
import domain_frontier as df
from domain_frontier import hashlib,need,scratch,here,Path,csv,argparse

def main(d):
    digest='87b4e40abe34b756419fc2f67f05a9107cd749f569a97a1ec75666a7dd1cfc91'
    need(hashlib.sha256((here/'CONTOUR_PROTOCOL.md').read_bytes()).hexdigest()==digest,'changed contour protocol')
    df.default='S16 S64 S256 T16 T64 T256 A64 C64 G16 G64 G256 L64 N16 N64 N256 Z16 Z64 Z256 W64'
    df.fields+=['hard1','hard2']
    sites=dict(town=dict(hard1=(31,1668,1242,False),hard2=(0,1194,1357,True)),
               second=dict(hard1=(5,680,549,True),hard2=(1,638,531,True)))
    names='S64 G64 T64 L64 N64 Z64 W64'.split()
    p=argparse.ArgumentParser(add_help=False)
    p.add_argument('--later',type=Path,help='separate 16-site diagnostic CSV for methods 31, 34, 35')
    p.add_argument('--corrected',action='store_true',help='also compare methods 31 and 36 in their own build')
    p.add_argument('--sensitivity',type=Path,help='Kitchen full 96-path CSV using same captures')
    args,rest=p.parse_known_args()
    sys.argv[1:]=rest
    df.domain_ids.update(X=31,Y=34,V=35,J=31,K=36)
    df.labels.update(X='Later 31',Y='Later 34',V='Later 35',J='Control 31',K='Revised 36')
    post=['X16','Y16','V16']
    if args.corrected:
        need(args.later,'--corrected needs --later')
        post+=['J16','K16']
    if args.later:names.extend(k for k in post if k!='J16')
    state={}
    def extra(d,track,poses,stores):
        if args.sensitivity:
            need(len(track)==8,'Kitchen only')
            state.update(track=track,stores={k:s for k,s in stores.items()})
        if not args.later:return
        # Keep the second build isolated. The sidecar hash identifies its version.
        for k in post:
            alt=d/('corrected' if k[0] in 'JK' else 'later')
            if not alt.exists():
                alt.mkdir()
                df.os.symlink(d/'sphere',alt/'sphere')
                df.run.build(alt/'engine')
            state[k]=df.comparison.fingerprint(df.run.files(alt/'engine'))
            df.log('later',k,state[k])
            df.run.MODES[k]=df.flags(k)
            stores[k]=df.capture(alt,k,track,poses)
            if args.sensitivity:state['stores'][k]=stores[k]
            for i in poses:
                a=df.sf.image(stores[k][i])
                b=df.sf.image(stores[{'X16':'N16','K16':'J16'}.get(k,'X16')][i])
                dv=df.np.abs(a-b)
                y,x,c=df.np.unravel_index(dv.argmax(),dv.shape)
                df.log('later delta',k,i,(dv.max(2)>0).sum(),(dv.max(2)>32).sum(),dv.max(),'at',x,y,c,b[y,x],a[y,x])
    def separate(scores,scene):
        if not args.later:return
        with args.later.open('w',newline='') as h:
            w=csv.DictWriter(h,fieldnames=['scene','build','mode',*scores[post[0]].keys()])
            w.writeheader()
            for k in post:w.writerow(dict(scene=scene,build=state[k],mode=k,**scores.pop(k)))
    df.main(d,{s:dict(hard_sites=z,plate_modes=names,extra_captures=extra) for s,z in sites.items()},separate)
    if args.sensitivity:
        import domain_confirm
        table=Path(rest[rest.index('--table')+1])
        with table.open() as h:rows={r['mode']:r for r in csv.DictReader(h)}
        if args.later:
            with args.later.open() as h:rows.update({r['mode']:dict(r,power='diagnostic') for r in csv.DictReader(h)})
        domain_confirm.score(d,rows,state['track'],args.sensitivity,state['stores'])
if __name__=='__main__':sys.exit(scratch.managed(main))
