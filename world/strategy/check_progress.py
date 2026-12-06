"""Focused replays in a staged public tree. Never edit shipped tables."""
import argparse
import csv
import subprocess
import sys
from pathlib import Path
from PIL import Image
import numpy as np

sys.dont_write_bytecode=True
from collective import need,scratch,log
import clearance_edge_summary,clearance_neighbor_summary

here=Path(__file__).resolve().parent

def run(name,*args):
    p=subprocess.run([sys.executable,'-B',here/(name+'.py'),*args],cwd=here,
                     text=True,stdout=subprocess.PIPE)
    if p.returncode:
        print(p.stdout[-3000:],file=sys.stderr)
        p.check_returncode()
    return p.stdout.splitlines()

def read(path):
    with path.open() as f:return {r['mode']:r for r in csv.DictReader(f)}

def controls(d):
    print(*run('check_policy','--part','baseline'),sep='\n')

def edge(d):
    print(*run('clearance_edge_test'),sep='\n')
    lines=run('clearance_edge','town','oracle')
    oracle=list(clearance_edge_summary.rows(lines,True))
    with (here/'clearance_oracle.csv').open() as f:
        table=list(csv.reader(f))
    want=[table[0]]+[r for r in table if r[0]=='town']
    match=sorted([list(map(str,r)) for r in oracle])==sorted(want)
    log('Town oracle matches',match,len(oracle)-1)
    lines=run('clearance_neighbor','town','check')
    rows=list(clearance_neighbor_summary.rows(lines))
    n=0
    for r in rows[1:]:
        if r[2]=='neighbors':
            n+=1
            need(int(r[6])==0,'contradictory neighbor answers')
            log(*r)
        elif r[2]!='subset' and isinstance(r[2],int):
            log(*r)
            need(r[2:5]==[1,1,1],'different endpoint answer')
    need(match and n==2,'oracle or endpoint replay changed')

def witness(d):
    rows=[x for x in run('clearance_replay') if x.startswith('replay ')]
    need(rows and len(rows)%8==0,'incomplete segment replay')
    for i in range(0,len(rows),8):
        group=rows[i:i+8]
        need([int(x.split()[1]) for x in group]==list(range(8)),'missing replay')
        print(*[x.split(' matrix')[0] for x in group],sep='\n')

def still(d):
    images=[]
    for k in ('P64','H64'):
        path=d/(k+'.png')
        print(*run('progress','second','--modes',k,'--still','6','--plate',path)[-2:],sep='\n')
        with Image.open(path) as im:
            need(im.size==(3840,2160),'wrong native store')
            images.append(np.asarray(im.convert('RGB')))
        path.unlink()
    delta=abs(images[0].astype('i2')-images[1]).max(2)
    y,x=np.unravel_index(delta.argmax(),delta.shape)
    log('P and H pose 6 changed, peak, xy',int((delta>0).sum()),int(delta.max()),int(x),int(y))

def audit(d):
    run('progress','second','--modes','','--frames','4','--audit','O64 L64','--table',d/'qa.csv')
    got=read(d/'qa_audit.csv');old=read(here/'progress_second_audit.csv')
    need(set(got)=={f'{k}64-{i}' for k in 'OL' for i in range(4)},'missing counters')
    for k,r in got.items():
        diff=[j for j,v in r.items() if v and old[k].get(j)!=v]
        log(k,{j:v for j,v in r.items() if v and (j.startswith('false') or j in
            ('proofSites','learned','newMoment','witnessX','witnessY'))},'changed fields',diff)

def guard(d):
    for repaired in (False,True):
        tag='repair' if repaired else 'guard'
        extra=['--repair','--also',here/'progress_guard.csv'] if repaired else []
        run('progress_guard','--frames','7','--modes','P64','--table',d/(tag+'.csv'),*extra)
        got=read(d/(tag+'_audit.csv'));old=read(here/('progress_'+tag+'_audit.csv'))
        need(set(got)=={f'P64-{i}' for i in range(7)},'missing guard states')
        total={j:sum(int(r[j]) for r in got.values()) for j in next(iter(got.values())) if j!='mode'}
        log(tag,total,'changed states',[k for k,r in got.items() if r!=old[k]])
        if repaired:need(not any(total[j] for j in ('blockedSimple','blockedGuarded','guardedConflict','openMidpoints')),
                         'positive or discarded representative failed')

def host(d):
    table=d/'copy.csv'
    src=here/'native_second.csv'
    old=read(src)
    # Supply only identity inputs. Previous results cannot stand in for new work.
    with table.open('w',newline='') as stream:
        w=csv.DictWriter(stream,['mode','source','packet'])
        w.writeheader()
        for k in ('H64','I64','A64','X64'):
            w.writerow(dict(mode=k,source=old[k]['source'],packet=old[k]['packet']))
    run('native_order',table,'--returns')
    fresh=read(table)
    for k in ('H64','I64','A64','H64-repeat1','H64-repeat2'):
        values={j:fresh[k][j] for j in ('returnChanged','returnPeak','returnSite','returnRGB')}
        log(k,values,'matches prior',all(old[k].get(j)==v for j,v in values.items()))

def routing(d):
    import native_host as h
    # Verify actual delivery in two distinct host paths at their own site order.
    old=read(here/'native_second.csv')
    src=h.build(d,h.run.WORLD/'engine')
    packet,_=h.packet(d,'second',None)
    for k in ('X64','Z64'):
        need((src,packet)==(old[k]['source'],old[k]['packet']),'source or packet drift')
        counts=h.launch(d,k,2,audit=2)[-1].sum(0)
        fields=(0,3,5,7,8,49,50)
        values={h.stats[j]:int(counts[j]) for j in fields}
        same=all(str(v)==old[k+'-allSites'][name] for name,v in values.items())
        log('ordered host',k,values,'same selected counts',same)
        need(counts[0] and counts[3] and not (counts[7] or counts[8]),'ordered host routing')
        need(counts[5] if k=='X64' else counts[50],'missing independent branch')

def main(d):
    tests={f.__name__:f for f in (controls,edge,witness,still,audit,guard,host,routing)}
    p=argparse.ArgumentParser()
    p.add_argument('--part',action='append',choices=tests)
    for k in p.parse_args().part or tests:
        log('checking',k)
        tests[k](d)

if __name__=='__main__':sys.exit(scratch.managed(main))
