"""Targeted public replays. See POSITIVE_CHECKS.md for scope and caveats."""
import argparse,csv,os,subprocess,sys
from pathlib import Path
sys.dont_write_bytecode=True
from collective import need,scratch,log
import sphere_lights

here=Path(__file__).resolve().parent
sdk=here.parents[1]/'sdk'

def run(name,*args):
    p=subprocess.run([sys.executable,'-B',here/(name+'.py'),*args],cwd=here,stdout=subprocess.PIPE,text=True)
    if p.returncode:
        print(p.stdout[-2800:],file=sys.stderr)
        p.check_returncode()
    return p.stdout

def rows(path):
    with path.open() as f:return {r['mode']:r for r in csv.DictReader(f)}

def build(d,device):
    for name,flags in [('contact',[]),('radiance',[]),('lens',[]),('lens',['-DASPECT_LENS_POLYNOMIAL'])]:
        if device:flags+=['-DOPENCL_TEST','-framework','OpenCL']
        subprocess.run(['clang++','-std=c++17','-O2','-Iinclude','tests/'+name+'.cpp',*flags,'-o',d/'test'],
                       cwd=sdk,check=True)
        subprocess.run([d/'test'],cwd=sdk,check=True)

def cpu(d):
    anchor="l.location=source['position']"
    for bad in ('',anchor+';'+anchor,sphere_lights.explicit(anchor)):
        try:sphere_lights.explicit(bad)
        except ValueError:continue
        raise ValueError('ambiguous lamp binding accepted')
    log(run('positive_check').strip())
    build(d,False)

def device(d):build(d,True)
def review(d):
    run('cycles_moment_review')
    for scene in ('town','second','sponza'):
        report=run('payable_select',scene,'--allow','O256 _256','--table',here/f'payable_{scene}.csv')
        log(report.strip())

def overlays(d):
    for scene in ('first','second'):
        table=d/(scene+'.csv')
        table.write_bytes((here/f'cycles_moment_{scene}.csv').read_bytes())
        kinds=['forward','arc','pick','spatial']
        need(all('source-'+k in rows(table) for k in ['stock']+kinds),'missing overlay control')
        log(run('cycles_positive','check',scene,'--kinds',*kinds,'--table',table).strip())

def lamps(d):
    table=d/'lamp.csv'
    run('cycles_positive','branch','first','--table',table)
    data=rows(table)
    old=rows(here/'cycles_moment_first.csv')
    for k in ('branch','diskbranch','defaultbranch'):
        values={j:data[k][j] for j in ('sphere','disk','outsideTolerance')}
        log(k,values,'same counts',all(old[k][j]==v for j,v in values.items()))
        need(int(values['outsideTolerance'])==0,'endpoint or normalization')
    need(data['diskbranch']['linearPair']==data['defaultbranch']['linearPair'],'disk count images differ')
    for k in ('shape-disk','shape-stock'):
        log(k,'vs default',*(data[k][j] for j in ('linearChanged','displayPeak','displayRMS')))

def packed(d):
    report=run('positive_packed','town','--smoke','--check')
    for line in report.splitlines():
        if line.startswith(('jobs/admitted','independent moment','finite-difference jet','lane vs group','direct vs complement')):
            print(line)
    need('independent moment RMS and peak' in report,'missing moment check')

def dense(d):
    report=run('positive_packed','second','--dense','--adaptive','--check')
    choices=[]
    for line in report.splitlines():
        if line.startswith(('jobs/admitted','independent moment','finite-difference jet','selected expensive','choice ')):
            print(line)
        if line.startswith('choice '):choices.append(float(line.split('replay peak ')[1].split()[0]))
    need(len(choices)==9,'incomplete adaptive replay')
    need(all(v>=0 and v<float('inf') for v in choices),'non-finite selection')
    log('largest selection difference',max(choices))

def world(d):
    report=run('positive_world','town','--smoke','jetarc jetlate signed')
    need(all(k in report for k in ('jetarc','jetlate','signed')),'missing route')
    log(report[-900:])

def paid(d):
    prev=os.environ.get('PAYABLE_CHECK_DARK')
    os.environ['PAYABLE_CHECK_DARK']='1'
    try:run('payable','second','--audit','_256','--audit-frames','2','--table',d/'paid.csv')
    finally:
        if prev is None:os.environ.pop('PAYABLE_CHECK_DARK',None)
        else:os.environ['PAYABLE_CHECK_DARK']=prev
    current=rows(d/'paid_audit.csv')
    prior=rows(here/'payable_rebind_audit.csv')
    ok=True
    for i in (0,1):
        k='_256-'+str(i)
        r=current[k]
        log(k,'same build',r['build']==prior[k]['build'],'anchor',r['anchor'])
        log(k,'delivery changes and peak',r['changed'],r['peak'])
        ok &= bool(int(r['anchor']))==bool(i)
        log(k,'early dark',r['darkShape'],'checked',r['extraDarkCalls'])
        ok &= int(r['darkShape'])==int(r['extraDarkCalls'])>0
        for kind in ('paid','clear','dark'):
            fields=[kind+end for end in ('Checked','Replay','Hardware','Double','Normalized')]
            log(k,kind,[r[j] for j in fields],r.get(kind+'Conflict','unknown'),'conflicts')
            ok &= int(r[fields[1]])>0 and all(int(r[j])==0 for j in fields[2:])
            ok &= int(r[kind+'Conflict'])==0
        if r['sites']:log('witness',r['sites'])
    need(ok,'inspect anchor, early dark coverage and visibility replay')

def main(d):
    steps={f.__name__:f for f in (cpu,device,review,overlays,lamps,packed,dense,world,paid)}
    p=argparse.ArgumentParser()
    p.add_argument('--part',action='append',choices=steps)
    a=p.parse_args()
    os.environ.pop('ASPECT_DISPOSABLE_CYCLES_CACHE',None)
    for k in a.part or steps:
        log('checking',k)
        steps[k](d)

if __name__=='__main__':sys.exit(scratch.managed(main))
