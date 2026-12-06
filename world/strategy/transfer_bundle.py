"""Isolate the segment bundle test in the previous (36) contour path."""
import sys
sys.dont_write_bytecode=True
from persistent import (argparse,scratch,frontier,run,log,need,edit,host,np,re,
                        contour_law,subprocess,shutil,auditBuild)
from contextlib import contextmanager
import domain_law
from primary_laws import direct
variants=('original','depth','joint')

def patch(root,k):
    if k=='original':return
    s=(root/'persistent.metal').read_text()
    f=s[s.index('inline bool meetsBundle'):s.index('// Append exactly')]
    if k=='depth':f=f[:f.index('    float3 c=')]+'    return true;\n}\n'
    mark='kernel void domainCells'
    edit(root,'domain_tile.metal',mark,f+mark)
    # Both receiver and emitter support are in current group coordinates.
    edit(root,'domain_tile.metal','domainBox(low.xyz-x-B-pad,high.xyz-x+B+pad,l,h)',
         'meetsBundle(low.xyz-x,high.xyz-x,B,D,r,max(pad,4e-6f*(1+length(x)+length(D)+length(B)+r)))')

def controls(root):
    # Normal timing uses an untouched host. Command boundary diagnostics
    # charge the actual moving grid once. Count resolved outputs only after
    # completion. Do not add per-node device atomics to this stage.
    mark='            beams.domain.buildCells(cb,a,z,beams.atlas);'
    edit(root,'world.mm',mark,'            boundary(cb,2,begin);\n'+mark)
    mark='        engine.beams.collect();'
    edit(root,'world.mm',mark,mark+r'''
        auto b=(uint32_t*)engine.beams.atlas.contents;
        unsigned slots=32400,h[4]={};
        auto cells=b+4*(b[0]+2*slots);
        for(unsigned l=0;l<engine.a.lightCount;l++)for(unsigned i=0;i<slots;i++){
            if(!b[4*(b[0]+2*i)+3])continue;
            unsigned n=cells[48*(l*slots+i)];
            h[n==0?0:n<=10?1:n==12?2:3]++;
        }
        printf("state %u %u %u %u\n",h[0],h[1],h[2],h[3]);''')
    host(root/'world')

def clocks(p,e,track):
    rows={k:[] for k in variants}
    for j,order in enumerate((variants,variants[::-1])):
        for k in order:
            with variant(e,k):
                out=p/(str(j)+k);counters={}
                q=run.invoke(e,p/'sphere','transfer',len(track),0,out,frames=p/'track.json',counters=counters)
                need(all('AC Power' in s.splitlines()[0] for s in q['power']),'changed power')
                csv=run.read(out/'frames.csv')
                dt=np.diff([float(csv[0]['begin_us'])]+[float(r['done_us']) for r in csv])/1000
                rows[k].append((dt,[q['gpu'],q['update'],q['launch_first'],q['metal']/1e6,q['rss']/1e6,counters['domain_compile_us']/1e3]))
                log('pass',j,k,q['mean'])
    for k,((a,c),(b,d)) in rows.items():
        dt=np.r_[a,b]
        log(k,'ms fps percentiles gpu update first MB RSS compile',np.round([dt.mean(),1000/dt.mean(),*np.percentile(dt,[50,95,99]),*np.mean([c,d],axis=0)],4))
    controls(e.parent)
    for k in variants:
        with variant(e,k):
            out=subprocess.check_output([e,'--scene',p/'sphere/scene.json','--frames',p/'track.json','--count','8',
                    '--out',p/('stage'+k),'--stages',*run.MODES['transfer'].split()],text=True)
            times=np.array(re.findall(r'^coverage_gpu_ms=(\S+)',out,re.M),float)
            states=np.array([s.split()[1:] for s in out.splitlines() if s.startswith('state ')],int)
            need(len(times)==len(states)==8,'stage count')
            log(k,'grid first / rest, empty / list / closed / fallback',times[0],times[1:].mean(),states.sum(0))

@contextmanager
def variant(e,k):
    path=e.parent/'domain_tile.metal';old=path.read_text()
    try:
        patch(e.parent,k)
        yield
    finally:path.write_text(old)

def verify(p,e,track):
    # Compare all stores. Adjudicate the opening pose separately with
    # denser same-model quadrature. These are exploratory post hoc tests.
    run.MODES['dense']=direct(-1,256)
    dense=run.invoke(e,p/'sphere','dense',1,0,p/'dense',[0],frames=p/'track.json')[0].astype(float)
    for k in variants:
        with variant(e,k):
            paths=run.invoke(e,p/'sphere','transfer',len(track),0,p/k,range(len(track)),frames=p/'track.json',paths_only=True)
        v=run.rgb(paths[0]);err=((v-dense)**2).mean(2)
        log(k,'pose 0 dense RMS',err.mean()**.5)
        if k=='original':
            ref=paths;reference=err;continue
        peak=n=0;total=0.
        for i in paths:
            diff=run.rgb(paths[i]).astype('i2')-run.rgb(ref[i])
            d=np.max(abs(diff),2);peak=max(peak,int(d.max()));n+=np.count_nonzero(d)
            total+=np.mean(diff.astype(float)**2)
            if i==0:
                y,x=np.unravel_index(d.argmax(),d.shape)
                log(k,'pose 0 peak',x,y,d[y,x],v[y,x],run.rgb(ref[i])[y,x],dense[y,x])
                if d.any():log('changed RMS old / new',reference[d>0].mean()**.5,err[d>0].mean()**.5)
        log(k,'all peak changed RMS',peak,n,(total/len(paths))**.5)
        shutil.rmtree(p/k)
    shutil.rmtree(p/'original')

def audit(p,e,track):
    import moment
    probe=p/'probe/world';shutil.copytree(e.parent,probe.parent)
    moment.instrument(probe.parent,'J')
    for k in variants[1:]:
        with variant(probe,k):
            result=subprocess.check_output([probe,'--scene',p/'sphere/scene.json','--frames',p/'track.json',
                '--count','2','--out',p/('queries'+k),*direct(36,16).split()],text=True)
            rows=np.array(re.findall(r'^response\d+=(\d+)',result,re.M),dtype='i8').reshape(2,-1)
            log(k,'rays / material / eligible',rows[:,:3].tolist())
    auditBuild(e,None);domain_law.options=direct
    for k in variants[1:]:
        with variant(e,k):contour_law.acquire(p,e,36,16,'audit'+k)

def main(d):
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('phase',choices=('clocks','verify','audit'))
    x=a.parse_args()
    for room in ('town','second'):
        p=d/room;p.mkdir()
        frontier.domain_ids['N']=36
        track,_=frontier.setup(p,room,['N16'])
        e=p/'engine/world'
        run.MODES['transfer']=direct(36,16)
        globals()[x.phase](p,e,track)
if __name__=='__main__':sys.exit(scratch.managed(main))
