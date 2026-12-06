"""Persistent motion-domain aperture tests on disposable native World builds."""
import sys,copy
sys.dont_write_bytecode=True
import domain_frontier as frontier,domain_scene,finite,occupied,contour_law
from finite import run,scratch,log,need,np,subprocess,re,argparse,shutil,comparison
letters={'S':-1,'T':23,'N':36,'J':44,'K':45,'L':46}
def edit(root,name,key,value):
    p=root/name;s=p.read_text()
    need(s.count(key)==1,'anchor '+key);p.write_text(s.replace(key,value))
def host(e):
    subprocess.run(['sh',e.parent/'build.sh'],check=True)
def timing(d,room,a):
    frontier.domain_ids.update({k:v for k,v in letters.items() if v>0})
    modes=[k+str(a.sites) for k,v in letters.items() if v in a.modes]
    track,_=frontier.setup(d,room,modes)
    if a.frozen:restore(d/'engine')
    frontier.timing(d,modes,track)

# A separate dispatch boundary measures actual moving discovery once,
# without warming the same state. Counters are consumed after completion.
CELLS=r'''
        auto &dom=engine.beams.domain;
        auto b=(uint32_t*)engine.beams.atlas.contents;
        auto cells=b+4*(b[0]+2*dom.slots());
        for(int bank=0;bank<(dom.primaryOnly?1:2);bank++){
            unsigned h[32]={};
            for(int l=0;l<engine.a.lightCount;l++)for(unsigned i=32400*bank;i<32400*(bank+1);i++){
                if(!b[4*(b[0]+2*i)+3])continue;
                auto c=cells+48*(l*dom.slots()+i);
                uint32_t status=c[0],reuse=c[4],event=c[5],prior=c[6];
                h[0]++;h[1]+=reuse==1;h[2]+=reuse==2;
                bool broad=prior&&prior!=12&&prior!=14;
                h[3]+=broad;h[4]+=reuse&&broad;
                h[5]+=status==0;h[6]+=status==12;h[7]+=status>0&&status<=10;
                h[8]+=status==11||status==13;
                h[9]+=reuse&&broad&&prior>1&&prior<=11;
                for(int j=0;j<7;j++)h[10+j]+=!!(event&(1u<<j));
                h[17]+=reuse&&broad&&status>0&&status<=10;
                h[18]+=reuse&&broad&&status==0;h[19]+=reuse&&broad&&status==12;
                h[20]+=prior&&prior!=status+1&&broad;
            }
            printf("law %d",bank);for(unsigned x:h)printf(" %u",x);puts("");
        }
'''
def stageBuild(e):
    edit(e.parent,'world.mm','            beams.domain.buildCells(cb,a,z,beams.atlas);',r'''            boundary(cb,2,begin);
            printf("raster %.6f\n",stageGPU[2]);
            beams.domain.buildCells(cb,a,z,beams.atlas);''')
    edit(e.parent,'world.mm','        engine.beams.collect();',r'''        engine.beams.collect();
        if(engine.stages && engine.beams.domain.occupied>=45){
            auto cb=[engine.queue commandBuffer];
            auto x=[cb computeCommandEncoder];
            Frame f=engine.a;f.eye.w=-1234;
            [x setComputePipelineState:engine.beams.domain.cells];
            [x setBytes:&f length:sizeof(f) atIndex:0];
            [x setBuffer:engine.beams.atlas offset:0 atIndex:1];
            [x dispatchThreads:MTLSizeMake(engine.beams.domain.slots(),f.lightCount,1) threadsPerThreadgroup:MTLSizeMake(64,1,1)];
            [x endEncoding];[cb commit];[cb waitUntilCompleted];
            check(cb.status==MTLCommandBufferStatusCompleted,@"validation");
            printf("lookup %.6f\n",1000*(cb.GPUEndTime-cb.GPUStartTime));
        }''')
    edit(e.parent,'domain_tile.metal','a.lampOptions[tid.y].w,cell);','a.lampOptions[tid.y].w,cell,a.eye.w==-1234);')
    edit(e.parent,'persistent.metal','float3 lamp,float r,device DomainCell &cell){','float3 lamp,float r,device DomainCell &cell,bool probe){')
    edit(e.parent,'persistent.metal','    cell.reserved=0;', '    if(!probe)cell.reserved=0;')
    edit(e.parent,'persistent.metal','    if(found<tiles){','    if(probe){cell.n=found;return;}\n    if(found<tiles){')
    # Count normal cells before the validation-only command writes its ID.
    f=e.parent/'world.mm';s=f.read_text()
    f.write_text(s.replace('        engine.beams.collect();','        engine.beams.collect(); if(engine.beams.domain.occupied>=44){'+CELLS+'}'))
    host(e)
def execute(p,e,m,n,tag,seq,indirect=False,stages=False,capture=()):
    path=p/'path.json';run.put(path,seq);out=p/tag
    flags=occupied.flags(m,n) if indirect else contour_law.options(m,n)
    cmd=[e,'--scene',p/'sphere/scene.json','--frames',path,'--count',str(len(seq)),'--out',out,*flags.split()]
    if stages:cmd+=['--stages']
    for i in capture:cmd+=['--save-frame',str(i)]
    s=subprocess.check_output(cmd,text=True)
    if stages:
        lookup=np.asarray(re.findall(r'^lookup (\S+)',s,re.M),float)
        if len(lookup):log(tag,'lookup first / rest',lookup[0],lookup[1:].mean())
        laws=np.asarray([l.split()[1:] for l in s.splitlines() if l.startswith('law ')],dtype=int)
        for k in range(1+indirect):
            h=laws[laws[:,0]==k,1:]
            need(len(h)==len(seq),'law stats')
            log(tag,'bank',k,'counts all',h.sum(0)[:21].tolist(),'per-frame validated successes',h[:,4].tolist())
        cost=[list(map(float,re.findall(pattern,s,re.M))) for pattern in [r'^raster (\S+)',r'^coverage_gpu_ms=(\S+)']]
        cost.append([float(r['gpu_ms']) for r in run.read(out/'frames.csv')])
        log(tag,'raster discovery shade+output first / rest',np.asarray(cost)[:,0],np.mean(np.asarray(cost)[:,1:],axis=1))
    return s
def stages(p,e,a,seq):
    for m in a.modes:
        tag='warm'+str(m)
        execute(p,e,m,a.sites,tag,seq,a.indirect,True)
    # Keep identical code except the reuse tests. This prices fresh discovery
    # with the same envelope policy. Different envelopes can change support.
    f=e.parent/'persistent.metal';s=f.read_text()
    f.write_text(fresh(s))
    for m in a.modes:
        if m>=45:execute(p,e,m,a.sites,'fresh'+str(m),seq,a.indirect,True)
    f.write_text(s)
def main(d):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('task',choices=['timing','stages','edits','hidden','fixture','audit','operation','ablate','stress','queries','paired','eventStress','containment'])
    parser.add_argument('--rooms',nargs='+',default=['town','second'])
    parser.add_argument('--modes',nargs='+',type=int,default=[44,45,46])
    parser.add_argument('--sites',type=int,default=16)
    parser.add_argument('--frozen',action='store_true')
    parser.add_argument('--guard',action='store_true')
    parser.add_argument('--simple',choices=['observe','guard'])
    parser.add_argument('--indirect',action='store_true')
    a=parser.parse_args()
    need(not (a.frozen and a.guard),'choose frozen or guarded')
    need(not a.guard or a.task!='timing','use paired for candidate timing')
    need(not a.simple or (a.task=='audit' and a.frozen),'simple diagnostics patch the frozen audit')
    if a.task=='containment':return containment(d)
    if a.task!='timing':
        e=occupied.build(d)
        if a.frozen:restore(e.parent)
        if a.guard:selectGuard(e.parent,True)
        log('engine',comparison.fingerprint(run.files(e.parent)))
        if a.task in ('stages','edits'):stageBuild(e)
        if a.task=='fixture':return fixture(d,e,a)
        if a.task=='hidden':e=occupied.instrument(d,e,True)
        if a.task=='audit':auditBuild(e,a.simple)
        if a.task=='operation':operationBuild(e)
        if a.task=='queries':
            import moment
            moment.instrument(e.parent,'J')
        if a.task=='ablate':stageBuild(e)
    for room in a.rooms:
        p=d/room;p.mkdir()
        if a.task=='timing':timing(p,room,a);continue
        (finite if room=='town' else domain_scene).prepare(p)
        seq=run.load(p/'sphere/frames.json')[:8]
        globals()[a.task](p,e,a,seq)
def auditBuild(e,simple):
    c=contour_law
    def patch(f):
        c.instrumentation(f);c.guarded(f);c.arcs(f,True,True);c.bands(f)
        if simple:simpleProbe(f,simple)
        f('world.mm','if(engine.beams.domain.cells){','if(false&&engine.beams.domain.cells){')
        f('domain.metal','|| SOURCE_METHOD==36\n    if(m.size==1','|| SOURCE_METHOD==36 || SOURCE_METHOD>=44\n    if(m.size==1')
    c.aperture_replay.install(e.parent,patch)
def audit(p,e,a,seq):
    for m in a.modes:contour_law.acquire(p,e,m,a.sites,p.name+str(m),len(seq))
def fixture(d,e,a):
    need(len(a.modes)==1,'one mode')
    e.parent.rename(d/'engine')
    contour_law.fixture(d,True,True,a.modes[0],marker=False)
def hidden(p,e,a,seq):
    for m in a.modes:
        s=execute(p,e,m,a.sites,str(m),seq,True)
        for l in s.splitlines():
            if l.startswith(('readers ','expanded ')):log(m,l)
def edits(p,e,a,seq):
    # Re-run actual inherited laws from their ORIGINAL anchors and compare
    # the complete live program. No re-centering in this first control.
    path=e.parent/'persistent.metal';base=path.read_text()
    seq=occupied.editSequence(p)
    shrink=copy.deepcopy(seq[4]);shrink['lights']=shrink['lights'][:1]
    shrink['lights'][0]['radius']*=.31
    seq=[seq[0],*seq[:5],shrink,shrink,*seq[4:]]
    frames=p/'edit.json';run.put(frames,seq)
    for m in a.modes:
        if m<45:continue
        path.write_text(base)
        k='copyLaw(dst.program,old[found].program);'
        edit(e.parent,path.name,k,k+'dst.program.reserved=old[found].program.reserved;')
        k='dst.program.n=gatherGroup'
        edit(e.parent,path.name,k,'dst.program.reserved=as_type<uint3>(D);'+k)
        k='copyLaw(cell,dst.program);'
        edit(e.parent,path.name,k,r'''if(found<tiles){
            cell.n=gatherGroup(b,p,group,dst.centre.xyz,dst.extent.xyz,as_type<float3>(dst.program.reserved),
                               dst.lamp.w,cell,0,SOURCE_METHOD==46);
            bool bad=cell.n!=dst.program.n;
            if(cell.n<=10&&!bad)for(uint j=0;j<cell.n;j++)bad|=any(cell.edge[j]!=dst.program.edge[j]);
            if(bad)cell.reserved.y|=64;
        }'''+k)
        s=execute(p,e,m,a.sites,'oracle'+str(m),seq,a.indirect,True)
        need(all(int(l.split()[18])==0 for l in s.splitlines() if l.startswith('law ')),'inherited program differs')
        run.MODES['law']=occupied.flags(m,a.sites) if a.indirect else contour_law.options(m,a.sites)
        paths=[]
        for name,text in [('warm',base),('cold',fresh(base))]:
            path.write_text(text)
            paths.append(run.invoke(e,p/'sphere','law',len(seq),0,p/name,range(len(seq)),frames=frames,paths_only=True))
        for i in range(len(seq)):
            diff=run.rgb(paths[0][i]).astype('i2')-run.rgb(paths[1][i])
            log('recenter',m,i,'peak pixels rms',abs(diff).max(),np.any(diff,2).sum(),np.mean(diff.astype(float)**2)**.5)
            need(i or not diff.any(),'cold launch differs')
        for name in ('warm','cold'):shutil.rmtree(p/name)
    path.write_text(base)
def fresh(s):
    return s.replace('if(containsLaw(old','if(false&&containsLaw(old').replace('found==tiles&&j<5','false&&found==tiles&&j<5')
def operationBuild(e):
    c=contour_law
    def patch(f):
        c.replay(f)
        f('world.mm','if(engine.beams.domain.cells){','if(false&&engine.beams.domain.cells){')
        f('world.mm','if(engine.aperture)engine.replay(true);','')
    c.aperture_replay.install(e.parent,patch)
def operation(p,e,a,seq):
    for m in a.modes:
        s=execute(p,e,m,a.sites,str(m),seq)
        data=np.array(re.findall(r'^replay 0 (\S+) (\S+) (\S+)',s,re.M),float)
        need(len(data)==len(seq) and data[:,1].min()>0,'replay')
        log(m,'isolated first / rest',data[0],data[1:].mean(0))
def ablate(p,e,a,seq):
    # Compare support and actual output with predicate pruning disabled,
    # and price replacing the joint segment exclusion by the old AABB test.
    path=e.parent/'persistent.metal';base=path.read_text()
    options={'on':base,'noEvents':base.replace('orderEvents(cell,p,o,B,D,r);',''),
        'loose':base.replace('    if(!domainBox(lo-B-pad','    return domainBox(lo-B-pad,hi+B+pad,D-r-pad,D+r+pad);\n    if(!domainBox(lo-B-pad')}
    frames=p/'path.json';run.put(frames,seq)
    for m in a.modes:
        run.MODES['law']=contour_law.options(m,a.sites)
        for k,s in options.items():
            path.write_text(s)
            tag=k+str(m)
            execute(p,e,m,a.sites,tag,seq,False,True)
            if k=='loose':continue
            imgs=run.invoke(e,p/'sphere','law',len(seq),0,p/k,range(len(seq)),frames=frames,paths_only=True)
            if k=='on':ref=imgs;continue
            for i in range(len(seq)):
                diff=run.rgb(imgs[i]).astype('i2')-run.rgb(ref[i])
                log('event delta',m,i,abs(diff).max(),np.any(diff,2).sum())
            for folder in ('on','noEvents'):shutil.rmtree(p/folder)
    path.write_text(base)
def simpleProbe(f,simple):
    f('world.mm','(1920*1088+4)*16','(1920*1088+8)*16')
    f('world.mm','contents+1920*1088-32,0,576','contents+1920*1088-32,0,640')
    f('world.mm','printf("audit");',r'''if(hist[144])printf("domain_compile_us=blocked %u cell %u light %u site %u size %u mass %.9g peak %.9g min_sine %.9g\n",
            hist[144],hist[145],hist[146],hist[147],hist[148],((float*)hist)[149],((float*)hist)[150],((float*)hist)[151]);
            printf("domain_compile_us=extra %u\n",hist[152]);printf("audit");''')
    mark='atomic_fetch_add_explicit(g.stats+index,1,memory_order_relaxed);\n                    if(b)'
    f('domain.metal',mark,'''if(index==138&&b){
                        atomic_fetch_max_explicit(g.stats+150,as_type<uint>(weight),memory_order_relaxed);
                        if(!atomic_fetch_add_explicit(g.stats+144,1,memory_order_relaxed)){
                            float q=abs(dot(m.edge[0],v))/len;
                            if(m.size==2)q=min(q,abs(dot(m.edge[1],v))/len);
                            uint data[7]={g.domainId,light,j,m.size,as_type<uint>(weight),0,as_type<uint>(q)};
                            for(uint k=0;k<7;k++)if(k!=5)atomic_store_explicit(g.stats+145+k,data[k],memory_order_relaxed);
                        }
                    }
                    '''+mark)
    if simple=='guard':
        k='if(simple)weight=domainArc(a,m,q,t,u,w);'
        f('domain.metal',k,'''if(simple){
            weight=domainArc(a,m,q,t,u,w);
            if(weight>0){
                float3 v=t*w-.0003f*a.N;
                if(sampleSupport(2,m,v)!=2){
                    if(g.stats)atomic_fetch_add_explicit(g.stats+152,1,memory_order_relaxed);
                    if(!bandClear(scene,a.origin,v))weight=0;
                }
            }
        }''')
def stress(p,e,a,seq):
    # Diagnostic chosen after observing a large warm/recenter difference.
    # Preserve both estimates and adjudicate the changed pixels separately.
    useEvents=a.task=='eventStress'
    seq=occupied.editSequence(p)[:5]
    f=copy.deepcopy(seq[-1]);f['lights']=f['lights'][:1];f['lights'][0]['radius']*=.31
    seq.append(f)
    if useEvents:seq=seq[:1]
    frames=p/'stress.json';run.put(frames,seq)
    def image(tag,m,n,start):
        run.MODES[tag]=contour_law.options(m,n)
        i=len(seq)-1
        v=run.invoke(e,p/'sphere',tag,len(seq)-start,start,p/tag,[i],frames=frames)[i]
        shutil.rmtree(p/tag)
        return v[:,:,:3].astype('i2')
    i=len(seq)-1
    warm=image('warm',46,16,0)
    path=e.parent/'persistent.metal';base=path.read_text()
    if useEvents:path.write_text(base.replace('orderEvents(cell,p,o,B,D,r);',''))
    cold=image('fresh',46,16,i)
    path.write_text(base)
    diff=np.max(abs(warm-cold),axis=2)
    y,x=np.unravel_index(diff.argmax(),diff.shape)
    ref=image('dense',-1,256,i)
    prev=image('prior',36,16,i);spiral=image('spiral',-1,16,i)
    log('peak x,y',x,y)
    for v in (ref,warm,cold,prev,spiral):
        err=((v-ref).astype(float)**2).mean(2)
        log(v[y,x],'RMS all / changed / >32',*[err[mask].mean()**.5 for mask in (diff>=0,diff>0,diff>32)])
def queries(p,e,a,seq):
    for m in a.modes:
        s=execute(p,e,m,a.sites,'q'+str(m),seq[:2])
        v=np.array(re.findall(r'^response\d+=(\d+)',s,re.M),dtype='i8').reshape(2,-1)
        if v.shape[1]>=40:v[:,:3]+=v[:,20:23]
        log(m,'shadow rays / material / eligible',v[:,:3].tolist())
eventStress=stress
oldArc='                if(simple)weight=domainArc(a,m,q,t,u,w);'
newArc='''                if(simple){
                    weight=domainArc(a,m,q,t,u,w);
#ifdef PERSISTENT_LAWS
                    // Nearly coincident roots can leave positive mass
                    // mapped outside support. Test the actual segment.
                    if(weight>0){
                        float3 v=t*w-.0003f*a.N;
                        if(sampleSupport(2,m,v)!=2&&!bandClear(scene,a.origin,v))weight=0;
                    }
#endif
                }'''
def selectGuard(root,enabled):
    a,b=(oldArc,newArc) if enabled else (newArc,oldArc)
    if b not in (root/'domain.metal').read_text():edit(root,'domain.metal',a,b)
hostChanges=[
('    bool bounce=true;','    bool bounce=true,mayToggleBounce=true;'),
('    engine.bounce=bounce;engine.prune=prune;','    engine.mayToggleBounce=interactive;engine.bounce=bounce;engine.prune=prune;'),
('bool reflect=false,noReflect=false,normals=false,glass=false;', 'bool reflect=false,noReflect=false,normals=false,glass=false,noGlass=false;'),
('else if([k isEqual:@"--glass"])glass=true;', '''else if([k isEqual:@"--no-glass"])noGlass=true;
        else if([k isEqual:@"--glass"])glass=true;'''),
('[--bypass] [--capture | --window]', '[--bypass] [--no-reflect] [--no-glass] [--capture | --window]'),
('    bool preferCeiling=false;', '''    check(!noGlass||(hard&&!glass),@"--no-glass requires packet hard rays and conflicts with --glass");
    bool preferCeiling=false;'''),
('        reflect=normals=glass=autoRoute=true;', '''        reflect=normals=autoRoute=true;
        glass=!noGlass;'''),
('                beams.domain.primaryOnly=sourceMethod>=44&&!surfaceBounce&&!features.x&&!features.z&&!gather&&!glassInterfaces;', '''                // Only static packet multipliers prove that the enabled
                // feature cannot read another surface. Any potential
                // consumer keeps the complete physical bank, even offscreen.
                if(sourceMethod>=44){
                    bool needed=(surfaceBounce&&(bounce||mayToggleBounce))||gather||glassInterfaces;
                    for(NSDictionary *m in s[@"materials"]){
                        needed|=features.x!=0&&number(m[@"metallic"])!=0;
                        needed|=features.z!=0&&number(m[@"transmission"]?:@0)!=0;
                    }
                    beams.domain.primaryOnly=!needed;
                    printf("primary_laws_only=%d\\n",int(!needed));
                }''')]
def selectHost(root,enabled):
    for old,new in hostChanges:
        a,b=(old,new) if enabled else (new,old)
        if b not in (root/'world.mm').read_text() or (not enabled and a in (root/'world.mm').read_text()):
            edit(root,'world.mm',a,b)
def prior_policy(root):
    need(root.resolve()!=(run.WORLD/'engine').resolve(),'restore requires disposable source')
    if not (root/'policy.metal').exists():return
    for name in ('world.mm','domain.h','domain.metal','domain_tile.metal'):
        p=root/name
        s=re.sub(r'^// policy begin\n.*?^// policy end\n','',p.read_text(),flags=re.M|re.S)
        if name=='domain_tile.metal':s=s.replace('uint4 edge[10];\n};','uint4 edge[10];};')
        p.write_text(s)
    (root/'policy.metal').unlink()
    sha=comparison.fingerprint(run.files(root))
    need(sha=='5524589809c8f921dd97922e2c9676f2f36fa7a0718809d121221707d2948852','different engine '+sha)
    log('effective pre-policy source',sha)

def prior_collective(root):
    prior_policy(root)
    # Disposable historical replay only. Remove delimited additions before
    # applying the existing, independently hash-checked reverse edits.
    need(root.resolve()!=(run.WORLD/'engine').resolve(),'restore requires disposable source')
    if not (root/'collective.h').exists():return
    for name in ('world.mm','world.metal','domain.metal','beams.metal','finite.metal'):
        p=root/name
        s=re.sub(r'^// collective begin\n.*?^// collective end\n','',p.read_text(),flags=re.M|re.S)
        p.write_text(s.replace('ARC_READER g,','BeamReader g,'))
    for name in ('collective.h','collective.metal'):(root/name).unlink()
    sha=comparison.fingerprint(run.files(root))
    need(sha=='65921d670f1053098581b82d2612ad7d356cc501d1fc7934620c267b8bbad5f9','different engine '+sha)
    log('effective pre-collective source',sha)
def restore(root):
    prior_collective(root)
    # Use on a disposable engine copy only.
    changed='noGlass=false' in (root/'world.mm').read_text()
    if changed:selectHost(root,False)
    selectGuard(root,False)
    if changed and (root/'world').exists():host(root/'world')
    sha=comparison.fingerprint(run.files(root))
    need(sha=='8de637499cf6970e4dc9192c761261212bab160616288610dfd159ab48748448','different engine '+sha)
    if (root/'freeze.json').exists() and (root/'world').exists():
        run.put(root/'freeze.json',dict(source=run.files(root),binary=run.sha(root/'world')))
    log('effective frozen',sha)
def paired(p,e,a,seq):
    # No image readback in clocks. Retain two sets only while comparing.
    frames=p/'frames.json';run.put(frames,seq)
    run.MODES['test']=contour_law.options(46,16)
    def invoke(tag,save):
        return run.invoke(e,p/'sphere','test',len(seq),0,p/tag,range(len(seq)) if save else (),frames=frames,paths_only=save)
    for i,g in enumerate((False,True,True,False)):
        selectGuard(e.parent,g)
        q=invoke(str(i),False);log('guard timing',g,q['mean'],q['gpu'],q['power'])
    for g in (False,True):
        selectGuard(e.parent,g)
        paths=invoke('image'+str(g),True)
        if not g:old=paths
    for i in range(len(seq)):
        v=run.rgb(paths[i]).astype('i2')-run.rgb(old[i])
        log('guard delta',i,abs(v).max(),np.any(v,axis=2).sum())
    for g in (False,True):shutil.rmtree(p/('image'+str(g)))

def containment(d):
    # Exercise the actual inclusion expression via the host SIMD library.
    # Real shader arithmetic and geometry are separately tested by edits.
    source=(run.WORLD/'engine/persistent.metal').read_text()
    law=source[source.index('inline bool containsLaw'):source.index('inline void copyLaw')]
    path=d/'contains.cpp'
    path.write_text('''#include <simd/simd.h>
#include <cmath>
#include <cstdio>
using namespace simd;
#define device
struct LocalLaw {float4 centre,extent,lamp;};
'''+law+r'''
int main(){
    unsigned seen=0,inside=0,admit=0;
    for(int exponent=-10;exponent<=16;exponent+=2){
        float s=std::ldexp(1.f,exponent);
        float3 c={s,-s,s},B={s/8,s/8,s/8};
        LocalLaw law={{s,-s,s,1},{s,s,s,0},{s,-s,s,s}};
        float r=s/4;
        // Approach a box face or a non-axial point of the sphere in
        // steps near one ulp of the packet scale. Include empty entries.
        for(int j=-4096;j<=128;j++){
            float dx=j*std::ldexp(s,-23);
            for(int sphere=0;sphere<2;sphere++){
                float3 x=c,l=c;
                if(sphere)l+=(.75f*s+dx)*float3{.6f,.8f,0};
                else x.y+=.875f*s+dx;
                LocalLaw empty=law;empty.centre.w=0;
                if(containsLaw(empty,x,B,l,r))return 1;
                bool valid=true;double q=0;
                for(int k=0;k<3;k++){
                    valid&=std::abs(double(x[k])-c[k])+B[k]<=s;
                    double z=double(l[k])-c[k];q+=z*z;
                }
                valid&=std::sqrt(q)+r<=s;
                bool use=containsLaw(law,x,B,l,r);
                if(use&&!valid)return 2;
                seen++;inside+=valid;admit+=use;
            }
        }
    }
    printf("near bounds %u geometrically inside %u admitted %u\n",seen,inside,admit);
    return !(admit&&admit<inside&&inside<seen);
}
''')
    subprocess.run(['clang++','-std=c++17','-O2',path,'-o',d/'contains'],check=True)
    subprocess.run([d/'contains'],check=True)
if __name__=='__main__':sys.exit(scratch.managed(main))
