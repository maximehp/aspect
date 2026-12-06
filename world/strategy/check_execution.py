"""Bounded public replays. See EXECUTION_CHECKS.md. No lane instrumentation."""
import argparse,csv,hashlib,os,re,subprocess,sys
from pathlib import Path
from PIL import Image

sys.dont_write_bytecode=True
from collective import need,scratch,log

here=Path(__file__).resolve().parent
expected='190022648a19c7e3dd5c9e6c3eae37c0b0530adcdc9f1c401193f8b88ae353c8'

def run(name,*args):
    p=subprocess.run([sys.executable,'-B',here/(name+'.py'),*args],cwd=here,stdout=subprocess.PIPE,text=True)
    if p.returncode:
        print(p.stdout[-2800:],file=sys.stderr)
        p.check_returncode()
    return p.stdout

def rows(path):
    with path.open() as f:return list(csv.DictReader(f))

def cpu(d):
    log(run('spatialopt_verify').strip())
    for room in ('town','second','sponza'):
        with Image.open(here/f'spatialopt_{room}.png') as im:
            need(im.n_frames==2,'expected two comparison states')
            digests=set()
            for i in range(2):
                im.seek(i)
                digests.add(hashlib.sha256(im.convert('RGB').tobytes()).digest())
            need(len(digests)==2,'duplicate comparison states')
            log(room,im.size,'distinct frames')

def confirmed():
    def read(tag,scene,expected):
        path=here/f'execution_confirmation_{tag}.csv'
        r=rows(path)
        need(sorted(x['mode'] for x in r)==sorted(expected.split()),str(path))
        for x in r:
            need(x['scene']==scene and x['power']=='AC' and int(x['n'])==8,'confirmation conditions')
            avg=(float(x['run1'])+float(x['run2']))/2
            need(abs(float(x['mean'])-avg)<2e-5 and abs(float(x['fps'])-1000/avg)<2e-5,'confirmation accounting')
        return {x['mode']:x for x in r}
    def ratio(base,new):
        a,b=[float(base[k])/float(new[k]) for k in ('run1','run2')]
        log(base['scene'],new['mode'],'over',base['mode'],'mean and orders',
            *(round(v,3) for v in (float(base['mean'])/float(new['mean']),a,b)))
    k=read('ac','second','_256 X256 L256 v256 w256')
    for a,b in [('_256','X256'),('_256','L256'),('w256','X256'),('v256','X256'),('X256','L256')]:
        ratio(k[a],k[b])
    for scene in ('town','second','sponza'):
        x=k if scene=='second' else read('x_'+scene,scene,'X256')
        z=read('sp_'+scene,scene,'ZG256 ZD256')
        old={r['mode']:r for r in rows(here/f'execution_{scene}.csv')}
        need(x['X256']['build']==old['X256']['build'] and z['ZG256']['build']==old['v256']['build'],'check generated source')
        need(any(r['scene']==scene and r['mode']=='ZD256' and r['build']==z['ZD256']['build']
                 for r in rows(here/'spatialopt_clocks.csv')),'spatial source')
        ratio(z['ZG256'],z['ZD256'])

def review(d):
    confirmed()
    host=run('hostexec_review')
    for line in host.splitlines():
        if line.startswith('FAILED'):log(line)
    need('FAILED omission replay' not in host,'inspect omitted host queries')
    report=run('execution_summary',here/'execution_second.csv','v256')
    log(*(s for s in report.splitlines() if s.strip() and s.split()[0] in ('X256','v256','_256')))

def sequence(d):
    out=d/'new'
    run('execution_sequence','second',out)
    need(sorted(p.name for p in out.iterdir())==[f'{i:06d}.png' for i in range(4)],'state sequence')
    h=hashlib.sha256()
    for i in range(4):
        with Image.open(out/f'{i:06d}.png') as im:
            need(im.size==(3840,2160),'native resolution')
            h.update(im.convert('RGB').tobytes())
    log('Kitchen L256 RGB8',h.hexdigest())
    need(h.hexdigest()==expected,'review changed native delivery')

def region(d):
    run('spatialopt','town','--audit','D64 E64','--audit-frames','1','--table',d/'check.csv')
    current=rows(d/'check_audit.csv')
    need(sorted(r['mode'] for r in current)==['D64-0','E64-0'],'missing comparison')
    refs=rows(here/'spatialopt_audit.csv')
    for r in current:
        ref,=[q for q in refs if q['scene']=='town' and q['mode']==r['mode']]
        keys='requests rays brdf admit reject capacity passed fused fitPass fold bent seam clear dark joined offConflict falseClear falseDark overlap sampled narrow narrowLit narrowKnown'.split()
        log(r['mode'],{k:r[k] for k in keys})
        log('different restricted fields',{k:ref[k] for k in keys if ref[k]!=r[k]})
        need(int(r['admit'])>0 and int(r['clear'])>0 and int(r['dark'])>0,'missing receiver work')
        need(all(int(r[k])==0 for k in ('offConflict','falseClear','falseDark')),'inspect sign disagreement')


def device(d):
    exe=d/'support'
    subprocess.run(['clang++','-std=c++17','-O2',here/'hostexec_support.cpp','-framework','OpenCL','-o',exe],
                   cwd=here,check=True)
    s=subprocess.check_output([exe],cwd=here,text=True)
    log(s.strip())
    need('65536 cases, 44059 hits, 21214 line exclusions, 15459 annulus exclusions' in s,'review changed device results')

def overlays(d):
    kinds='stock forward small fused curve direct proof closurecheck countcurve trafficcell audit_early'.split()
    for scene in ('first','second'):
        for prefix,requested in [('',kinds),('keys_','stock forward keyidle keycurve countkey traffickey'.split())]:
            table=d/(prefix+scene+'.csv')
            table.write_bytes((here/('hostexec_'+table.name)).read_bytes())
            keys={r['mode'] for r in rows(table)}
            log('rebuilt without prior digest',scene,[k for k in requested if 'source-'+k not in keys])
            log(run('hostexec','check',scene,'--table',table,'--kinds',*requested).strip())

def host(d):
    report=run('hostexec','smoke','first','--kinds','stock','forward','fused','--table',d/'smoke.csv')
    log(report[-1400:])
    values=re.findall(r'^(stock|forward|fused) +(\d+) +(\d+) +(\d+) +(\d+) ',report,re.M)
    need([r[0] for r in values]==['stock','forward','fused'] and all(int(r[-1])==48465 for r in values),'inspect actual Cycles work')

def main(d):
    steps={f.__name__:f for f in (cpu,review,sequence,region,device,overlays,host)}
    p=argparse.ArgumentParser()
    p.add_argument('--part',choices=steps,action='append')
    a=p.parse_args()
    os.environ.pop('ASPECT_DISPOSABLE_CYCLES_CACHE',None)
    os.environ.pop('PAYABLE_CHECK_DARK',None)
    for k in a.part or steps:
        log('checking',k)
        steps[k](d)

if __name__=='__main__':sys.exit(scratch.managed(main))
