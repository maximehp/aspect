"""Post-study regression checks using temporary public copies only."""
import argparse,csv,os,re,subprocess,sys
from pathlib import Path
from PIL import Image

sys.dont_write_bytecode=True
from collective import need,scratch,log

here=Path(__file__).resolve().parent
sdk=here.parents[1]/'sdk'

def run(name,*args,quiet=False):
    p=subprocess.run([sys.executable,'-B',here/(name+'.py'),*args],cwd=here,
                     stdout=subprocess.PIPE,text=True)
    if p.returncode:
        print(p.stdout[-2400:],file=sys.stderr)
        p.check_returncode()
    if not quiet:print(p.stdout[-1200:],flush=True)
    return p.stdout

def table(path):
    with path.open() as f:return {r['mode']:r for r in csv.DictReader(f)}

def build(d,*flags):
    subprocess.run(['clang++','-std=c++17','-O2','-Iinclude','tests/contact.cpp',*flags,
                    '-o',d/'test'],cwd=sdk,check=True)
    subprocess.run([d/'test'],cwd=sdk,check=True)

def cpu(d,a):
    run('surviving_test')
    run('survivor_predicate')
    build(d)
    run('survivor_review',quiet=True)
    run('contact_review',quiet=True)

def device(d,a):
    build(d,'-DOPENCL_TEST','-framework','OpenCL')

def overlays(d,a):
    for s in ('first','second'):
        run('cycles_adopt','check',s,'--table',here/('cycles_'+s+'.csv'))

def cycles(d,a):
    path=d/'live.csv'
    run('cycles_adopt','spatialtruth','first','--table',path,'--kinds','stock',quiet=True)
    run('cycles_adopt','audit','first','--table',path,'--kinds','spatialaudit','--levels','1',quiet=True)
    data=table(path)
    for i in (0,1):
        r=data['spatialtruth-'+str(i)]
        log('independent checks',i,r['records'],r['packetMissing'],r['wrongGeometry'],r['wrongHardware'])
        need(int(r['records'])>0 and all(int(r[j])==0 for j in ('packetMissing','wrongGeometry','wrongHardware')),
             'Cycles independent geometry disagreement')
    r=data['check-spatialaudit-1']
    log('threads, total, reused, wrong',*(r[j] for j in ('shadowThreads','total','reused','wrong')))
    need(int(r['total'])==int(r['shadowThreads'])==15432045 and int(r['reused'])>0 and int(r['wrong'])==0,'Cycles reuse')

def continuous(d,a):
    run('surviving','town','--audit','g64 y64','--verify','g64','--audit-frames','1',
        '--table',d/'continuous.csv',quiet=True)
    rows=table(d/'continuous_audit.csv')
    for k in ('g64','y64'):
        r=rows[k]
        log(k,{j:r[j] for j in ('requests','rays','shade','learned','split','tested','excluded',
                                'falseDead','viol','verifyChanged','verifyPeak') if j in r})
        need(min(int(r[j]) for j in ('requests','tested','excluded'))>0,'empty audit')
        need(int(r['falseDead'])==int(r['viol'])==0,'Town sampled counterexample')
        if k=='g64':need(int(r['verifyChanged'])==0,'Town audit changed delivered output')

def opening(d,a):
    out=d/'opening.csv';plate=d/'opening.png'
    run('survivor_witness','second','--modes','a256 P256','--site','0','2438','390',
        '--plate',plate,'--table',out,quiet=True)
    old=table(here/'survivor_narrow.csv')
    rows=table(out)
    with Image.open(plate) as image:
        image.load()
        log('plate size',image.size,'a, P, Cycles RGB at native witness',
            [image.getpixel((96+186*i,134)) for i in range(3)])
    for k in ('a256','P256'):
        key=k+'-0-2438-390-0'
        values={j:rows[key][j] for j in ('pixel','liveBeforeDraw','queries','mismatch','reference','value')}
        log(k,values)
        need(all(old[key][j]==v for j,v in values.items()),'inspect changed witness')

def guard(d,a):
    for k,source in [('e64','guard'),('j64','allguard')]:
        path=d/(k+'.csv')
        run('survivor_guard_check','second','--modes',k,'--frames','2','--table',path,quiet=True)
        old=table(here/('survivor_'+source+'.csv'))
        records=table(path)
        for i in range(2):
            key=k+'-'+str(i)
            report={j:records[key][j] for j in ('excluded','reopened','wrongReopen','wrongRetain','reverseVetoTrue')}
            log(key,report,'same selected counts',all(old[key][j]==v for j,v in report.items()))
            need(int(report['excluded'])>0 and int(report['wrongReopen'])==0,'inspect guard replay')

def glass(d,a):
    report=run('surviving_exit','--audit',*(['--vase',a.vase] if a.vase else []),quiet=True)
    rows=[]
    for i,line in enumerate(report.splitlines()):
        if 'actual delivered routes' in line or 'transmissions,TIR' in line:
            print(line)
            if 'transmissions,TIR' in line:print(report.splitlines()[i+1])
        if "'falseDead'" in line:
            counts={k:int(v) for k,v in re.findall(r"'(requests|rays|shade|tested|excluded|falseDead|viol|verifyChanged|verifyPeak)': (\d+)",line)}
            log(line[:line.find('{')],counts)
            rows.append(counts)
    need(report.count('actual delivered routes')==2 and len(rows)==2,'missing glass checks')
    need(all(r['requests']>0 and r['tested']>0 and r['falseDead']==r['viol']==0 for r in rows)
         and rows[-1]['excluded']>0,'inspect exit audit')

def main(d):
    steps={f.__name__:f for f in (cpu,device,overlays,cycles,continuous,opening,guard,glass)}
    p=argparse.ArgumentParser()
    p.add_argument('--part',choices=steps,action='append')
    p.add_argument('--vase',type=Path)
    a=p.parse_args()
    os.environ.pop('ASPECT_DISPOSABLE_CYCLES_CACHE',None)
    for k in a.part or steps:
        log('checking',k)
        steps[k](d,a)

if __name__=='__main__':sys.exit(scratch.managed(main))
