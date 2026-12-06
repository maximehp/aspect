"""Matched direct-only control and proof that unused chart work can disappear."""
import sys
sys.dont_write_bytecode=True
from persistent import (argparse,scratch,frontier,run,log,need,edit,host,np,re,
                        contour_law,subprocess,shutil,auditBuild,stageBuild)
import domain_law

def direct(m,n):return contour_law.options(m,n)+' --no-reflect --no-glass'

def timed(p,e,full,track):
    original=frontier.binary
    frontier.binary=lambda _,k:full if k=='B16' else e
    try:frontier.timing(p,['J16','K16','L16','B16'],track)
    finally:frontier.binary=original
    # Independent discovery boundary. Count both banks when forced.
    for name,exe in [('auto',e),('full',full)]:
        stageBuild(exe)
        out=subprocess.check_output([exe,'--scene',p/'sphere/scene.json','--frames',p/'track.json','--count','8',
            '--out',p/name,'--stages',*direct(46,16).split()],text=True)
        need('primary_laws_only='+str(int(exe==e)) in out and 'reflection=0' in out and 'glass=0' in out,'wrong branch')
        v=np.array(re.findall(r'^coverage_gpu_ms=(\S+)',out,re.M),float)
        rows=np.array([s.split()[1:] for s in out.splitlines() if s.startswith('law ')],int)
        for b in range(1+int(exe==full)):
            h=rows[rows[:,0]==b,1:]
            need(len(h)==len(v)==8,'stage count')
            log(name,'bank',b,'grid first/rest',v[0],v[1:].mean(),'counts',h.sum(0)[:17])

def check(p,e,full,track):
    # Verify auto vs forced hidden work, ordinary profile and direct scope.
    scene=p/'sphere';frames=p/'track.json'
    run.MODES['ordinary']=contour_law.options(46,16)
    def imgs(exe,k,name):
        return run.invoke(exe,scene,k,len(track),0,p/name,range(len(track)),frames=frames,paths_only=True)
    ref=imgs(e,'L16','auto')
    for exe,k,name in ((full,'L16','full'),(e,'ordinary','ordinary')):
        test=imgs(exe,k,name);peak=n=0
        for i in range(len(track)):
            v=run.rgb(test[i]).astype('i2')-run.rgb(ref[i])
            peak=max(peak,int(abs(v).max()));n+=int(np.any(v,axis=2).sum())
        log(name,'peak / changed pixels',peak,n)
        shutil.rmtree(p/name)
    # A positive transmission multiplier must keep the physical bank.
    # This one-pose edit only checks scope and parser handling.
    packet=run.load(scene/'scene.json')
    cmd=[e,'--scene',scene/'scene.json','--frames',frames,'--count','1']
    def proof(name,flags,bank):
        out=subprocess.check_output([*cmd,'--out',p/name,*flags.split()],text=True)
        need('primary_laws_only='+str(bank) in out,'unexpected chart choice')
        log(name,'primary only',bank)
    metal=any(m['metallic']!=0 for m in packet['materials'])
    proof('normal',run.MODES['ordinary'],int(not metal))
    packet['materials'][0]['transmission']=.5
    run.put(scene/'scene.json',packet)
    proof('glass',run.MODES['ordinary']+' --no-reflect',0)
    for i,x in enumerate(('--glass','--glass-interfaces 2')):
        result=subprocess.run([*cmd,'--out',p/str(i),*direct(46,16).split(),*x.split()],capture_output=True,text=True)
        need(result.returncode and 'glass' in result.stderr,'conflict should fail')

def diagnostic(p,e,phase):
    if phase=='audit':
        auditBuild(e,None);domain_law.options=direct
        for m in (36,46):contour_law.acquire(p,e,m,16,'audit'+str(m))
        return
    if phase=='queries':
        import moment
        moment.instrument(e.parent,'J')
    else:
        from persistent import operationBuild
        operationBuild(e)
    for m in ((44,45,46) if phase=='queries' else (-1,36,46)):
        count=2 if phase=='queries' else 8
        s=subprocess.check_output([e,'--scene',p/'sphere/scene.json','--frames',p/'track.json','--count',str(count),
            '--out',p/('q'+str(m)),*direct(m,16).split()],text=True)
        if phase=='queries':
            rows=np.array(re.findall(r'^response\d+=(\d+)',s,re.M),dtype='i8').reshape(count,-1)
            log(m,'rays / material / eligible',rows[:,:3].tolist())
        else:
            rows=np.array(re.findall(r'^replay 0 (\S+) (\S+) (\S+)',s,re.M),float)
            need(len(rows)==count,'replay')
            log(m,'isolated first/rest',rows[0],rows[1:].mean(0))

def main(d):
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('phase',choices=('timed','check','audit','queries','operation'))
    a.add_argument('--rooms',nargs='+',default=['town','second'])
    x=a.parse_args()
    frontier.domain_ids.update(J=44,K=45,L=46,B=46)
    for room in x.rooms:
        p=d/room;p.mkdir()
        modes=['J16','K16','L16','B16']
        track,_=frontier.setup(p,room,modes)
        for k in modes:run.MODES[k]=direct(frontier.domain_ids[k[0]],16)
        e=p/'engine/world'
        if x.phase not in ('timed','check'):
            diagnostic(p,e,x.phase);continue
        full=p/'both/world';shutil.copytree(e.parent,full.parent)
        edit(full.parent,'world.mm','beams.domain.primaryOnly=!needed;','(void)needed;beams.domain.primaryOnly=false;')
        edit(full.parent,'world.mm','int(!needed)','int(beams.domain.primaryOnly)')
        host(full)
        globals()[x.phase](p,e,full,track)
if __name__=='__main__':sys.exit(scratch.managed(main))
