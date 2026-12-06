"""Select a specialization from paid measurements. Never infer optical acceptance."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import argparse,time,shutil
import payable as p
from payable import run,need,log

def select(rows,n):
    # Scores use no scene identity or held-out timings.
    return min(rows,key=lambda k:rows[k]['cold']+rows[k]['pre']/n)

def read(a):
    rows={r['mode']:r for r in run.read(a.table)}
    need(all(r['scene']==a.scene and r['power']=='AC' and float(r['radius'])==1 and int(r['n'])==8
             for r in rows.values()),'expected primary paired AC table')
    return {k:dict(build=rows[k]['build'],**{v:float(rows[k][v]) for v in ('cold','pre','early','run1','run2')}) for k in a.allow.split()}

def replay(a):
    rows=read(a);n=a.lifetime
    t=time.perf_counter_ns()
    for i in range(1000):k=select(rows,n)
    ns=(time.perf_counter_ns()-t)/1000
    def held(j):return rows[j]['early']+rows[j]['pre']/n
    # Include both calibration orders, each with assembly and the first
    # complete state. Report actual collection of all four states too.
    paid=sum(2*(r['pre']+r['cold']) for r in rows.values())
    collected=paid+sum(6*r['early'] for r in rows.values())
    wall=held(k)+paid/n
    reverse=min(rows,key=lambda j:rows[j]['run1']+rows[j]['pre']/n)
    log(dict(scene=a.scene,n=n,choice=k,lookup_ns=round(ns),states123_ms=rows[k]['early'],
             projected_ms=round(held(k),3),projected_fps=round(1000/held(k),3),
             regret_percent=round(100*(held(k)/min(map(held,rows))-1),2),
             calibration_ms=round(paid,2),collection_ms=round(collected,2),
             projected_with_pilots_ms=round(wall,3),projected_with_pilots_fps=round(1000/wall,3),
             reverseChoice=reverse,reverse_ms=rows[reverse]['run2']))
    return k

def live(d):
    a=args
    start=time.monotonic()
    p.install();a.radius=1
    keys=a.allow.split()
    rows={}
    if not a.pilot:
        rows=read(a);keys=[select(rows,a.lifetime)]
    track,_=p.prepare(d,a,keys)
    for k in keys:
        sha=p.s.comparison.fingerprint(run.files(p.exe(d,k).parent))
        if not a.pilot:
            need(rows[k]['build']==sha,'renderer changed, recalibrate')
            continue
        # The usual interval statistic requires multiple frames. Read
        # this one paid completion directly, with no capture.
        tag='pilot'+k
        out=p.s.a.invoke(d,p.exe(d,k).parent,k,1,tag)
        need('native=3840x2160' in out and 'capture=0 window=0' in out,'pilot profile')
        data=run.read(d/tag/'frames.csv')
        need(len(data)==1 and int(data[0]['frame'])==0,'pilot completion')
        begin=float(data[0]['begin_us'])
        rows[k]=dict(pre=begin/1000,cold=(float(data[0]['done_us'])-begin)/1000)
        log(k,rows[k])
    choice=select(rows,a.lifetime)
    ready=time.monotonic()
    need(not a.plate.exists() and a.pose in track,'new PNG and registered pose required')
    i=track.index(a.pose)
    files=run.invoke(p.exe(d,choice),d/'sphere',choice,i+1,0,d/'out',[i],frames=d/'track.json',paths_only=True)
    shutil.copyfile(files[i],a.plate)
    log(dict(choice=choice,setup_s=ready-start,through_png_s=time.monotonic()-start))

if __name__=='__main__':
    t=argparse.ArgumentParser()
    t.add_argument('scene',choices=['town','second','sponza'])
    t.add_argument('--table',type=Path)
    t.add_argument('--packet',type=Path)
    t.add_argument('--allow',default='O256 Q256')
    t.add_argument('--lifetime',type=int,default=600)
    t.add_argument('--pilot',action='store_true')
    t.add_argument('--pose',type=int,default=1)
    t.add_argument('--plate',type=Path)
    args=t.parse_args()
    need(args.lifetime>0 and (args.plate if args.pilot else args.table),'supply a table or pilot output')
    need(set(args.allow.split())<=set('O256 Q256 _256 0256'.split()) and args.allow.split(),'choose equivalent-budget trial modes')
    if args.scene=='sponza' and args.packet and not args.pilot:
        raise SystemExit('use registered public input or recalibrate the supplied packet')
    if args.plate:raise SystemExit(p.scratch.managed(live))
    else:replay(args)
