"""Merge only the scalar exports from the registered surviving.py runs."""
from pathlib import Path
import argparse,csv

def reduce(root,output,names):
    clocks='mode scene bands radius secondary mean fps p50 p95 p99 run1 run2 gpu update first metal rss compile pre power start end n'.split()
    for suffix in ('','_audit','_stages','_image','_delta'):
        rows=[]
        for name in names:
            source=root/(name+suffix+'.csv')
            if not source.exists():continue
            with source.open() as stream:
                for row in csv.DictReader(stream):
                    if not suffix:row={k:row[k] for k in clocks}
                    rows.append(dict(track=name,**row))
        if rows:
            fields=list(dict.fromkeys(k for row in rows for k in row))
            with (output/('surviving'+(suffix or '_clock')+'.csv')).open('w',newline='') as stream:
                table=csv.DictWriter(stream,fieldnames=fields,lineterminator='\n')
                table.writeheader();table.writerows(rows)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('output',type=Path)
    p.add_argument('names',nargs='+')
    a=p.parse_args();reduce(a.root,a.output,a.names)
