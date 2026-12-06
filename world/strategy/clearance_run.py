"""One real nominal ray seeds a reusable clearance function in World."""
import sys
sys.dont_write_bytecode=True
from shared_run import *
import policy
basic='H o single paid wave quick pair seek fine continue'.split()
def source(k):
    trim=k.startswith("n_")
    k=k.removeprefix("n_")
    opt=dict(REFINE=k in ('fine','continue','dense','gap'),SEEK=k=='seek',CONTINUE=k in ('continue','gap'),FAST=k in ('quick','pair','seek','fine','continue','slab','bank','batch','dense','gap','build'),SINGLE=k=='single',SEED_ONLY=k=='paid',PAIR=k in ('pair','seek'),BUDGET=512)
    s=''.join(f'#define CLEAR_{i} {int(v)}\n' for i,v in opt.items())
    s+=(M.here/'clearance.metal').read_text()
    if trim:
        s=s.replace('2e-6f*(scale+length(shift)+length(lo)+length(hi))','5e-7f*(1+max(max(length(origin),length(endpoint)),max(length(shift),max(length(lo),length(hi)))))')
    if k in ('slab','bank'):
        i=s.index('inline float clearBox(');j=s.index('// The supplied direction',i)
        s=s[:i]+(M.here/'clearance_slab.metal').read_text()+s[j:]
    if opt['SINGLE']:
        i=s.index('        float score=clearBox(');j=s.index('        if(ptr&0x80000000u)',i)
        s=s[:i]+'''        bool leaf=ptr&&!(ptr&0xc0000000u);
        if(!domainBox(lo-origin-pad,hi-origin+pad,endpoint-origin,endpoint-origin)){
            i=next;continue;
        }
        float score=0;
'''+s[j:]
        s=s.replace('if(clearPolygon(p+ptr,shift,origin,endpoint,pad,exact))clearKeep(c,exact);','if(clearPolygon(p+ptr,shift,origin,endpoint,pad,exact)){}')
    if opt['CONTINUE']:
        s=s.replace('        else{c.info.xyz=uint3(3,ptr,group);return c;}','''        else if(!c.info.y){c.info.y=ptr;c.info.z=group;}
        else{c.info.xyz=uint3(3,ptr,group);return c;}''')
    return s
def patch(e,k):
    if k in ('o','H'):return
    family=k=='family'
    if family:k='gap'
    f=lambda a,b:M.edit(e,'domain.metal',a,b)
    mark='inline float3 domainResponse('
    f(mark,source(k)+'\n'+(M.here/'clearance_wave.metal').read_text()+'\n'+mark)
    mark='    // Instrumentation hook.'
    f(mark,mark+'''
    ClearRead firstClear={},nextClear={};
    if(!shape&&!a.inside){
        ClearCert empty={};
        ClearCert c0=clearScout(g.atlas,a,0,empty);
        firstClear=clearPrepare(c0,g.atlas,a.origin,D,radius);
#if CLEAR_PAIR
        ClearCert c1=clearScout(g.atlas,a,1,c0);
        nextClear=clearPrepare(c1,g.atlas,a.origin,D,radius);
#endif
        // Clear launch audit
    }''')
    mark='        if(answer==3)continue;'
    f(mark,'''        if(!shape&&!a.inside){
            bool yes=clearUse(firstClear,a.origin,seg);
#if CLEAR_PAIR
            bool next=clearUse(nextClear,a.origin,seg);
            yes|=next;
#endif
            // Clear answer audit
            if(yes)answer=1;
        }
'''+mark)
    k=k.removeprefix('n_')
    if k in ('batch','dense','gap','build','bank'):
        import clearance_batch
        if family:
            import clearance_family
            clearance_family.install(e)
        clearance_batch.patch(e,k)
def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=('town','second'))
    p.add_argument('action',choices=['smoke','check','time','stages','all'])
    p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    p.add_argument('--modes',nargs='+',default=basic,choices=basic+'slab bank batch dense gap build family n_wave n_slab n_pair n_seek n_continue'.split())
    p.add_argument('--orders',type=int,choices=[1,2],default=2)
    p.add_argument('--history',action='store_true')
    a=p.parse_args()
    if len(a.modes)!=len(set(a.modes)):p.error('duplicate mode')
    if a.history and (a.action not in ('check','all') or
                      set(a.modes)-set('o wave slab gap n_wave n_slab n_pair n_seek n_continue'.split())):
        p.error('history requires check with a supported 112-byte record')
    if a.action in ('check','all') and 'o' not in a.modes:p.error('checks require o')
    need(M.comparison.fingerprint(run.files(a.src)).startswith('4c11174ae76a0ce7'),'source drift')
    M.setup(d,a.scene,['N64'],a.src)
    frames=run.load(d/'track.json')
    run.put(d/'pair.json',[frames[i] for i in (0,6)])
    run.put(d/'four.json',[frames[i] for i in (0,1,5,6)])
    for k in a.modes:
        e=d/k;shutil.copytree(d/'engine',e);patch(e,k)
        run.MODES[k]=flags(64,k)
        if a.action=='smoke':invoke(d,e,k,d/('smoke'+k),n=1);log('smoke',k)
    if a.action=='stages':stages(d,a)
    if a.action in ('time','all'):timed(d,a)
    if a.action in ('check','all'):
        import clearance_verify
        a.modes=['o']+[k for k in a.modes if k!='o']
        clearance_verify.check(d,a)
if __name__=='__main__':sys.exit(scratch.managed(main))
