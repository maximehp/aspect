"""Postselected independent checks of spatial extrema, using the retained RGB triplets."""
import argparse
from pathlib import Path
import survivor as s
import survivor_images as im
from survivor_review import read
from survivor import need,log

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scene',choices=['town','second','sponza'])
    p.add_argument('--packet',type=Path)
    p.add_argument('--radius',type=float,default=1)
    p.add_argument('--source',type=Path,required=True)
    p.add_argument('--pairs',required=True,help='Space-separated earlier/later mode names, as stored in the image table.')
    p.add_argument('--table',type=Path,required=True)
    args=p.parse_args()
    rows=read(args.source)
    shots=read(args.source.with_name(args.source.stem+'_images.csv'))
    need(all(r['scene']==args.scene and float(r['radius'])==args.radius for r in rows.values()),'wrong external packet')
    s.prepare(d,args,[])
    out={}
    for pair in args.pairs.split():
        a,b=pair.split('/')
        row=shots[b]
        if row['against']==a:
            values=row['site']+' '+row['rgb']
        else:
            values=' '.join(row['pair_'+a].split()[3:])
        state,x,y,*rgb=map(int,values.split())
        i=min(max(2,x-120),3598);j=min(max(2,y-120),1918)
        need(i<=x<i+240 and j<=y<j+240,'outside physical crop')
        ref=im.reference(d,args,(i,j),True)[state,:,y-j,x-i].astype(int)
        vec=lambda v:' '.join(map(str,v))
        out[pair]=dict(scene=args.scene,radius=args.radius,frame=state,x=x,y=y,first=vec(rgb[:3]),second=vec(rgb[3:6]),
                       cpu=vec(ref[0]),half1=vec(ref[1]),half2=vec(ref[2]))
        log(pair,out[pair])
        s.M.table(args.table,out)

if __name__=='__main__':s.scratch.managed(main)
