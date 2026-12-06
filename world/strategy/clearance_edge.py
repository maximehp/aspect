"""Coupled functional exclusions on the same disposable World packets."""
from clearance_run import *
import clearance_verify as verify

def patch_edge(e,k):
    if k in ('o','gap','batch'):
        patch(e,k);return
    patch(e,'batch')
    def f(a,b):M.edit(e,'domain.metal',a,b)
    def t(a,b):M.edit(e,'domain_tile.metal',a,b)
    def span(x,y,replacement):
        s=(e/'domain.metal').read_text()
        f(s[s.index(x):s.index(y,s.index(x))],replacement)
    mark='#include "domain_tile.metal"'
    f(mark,f'#define EDGE_TIGHT {int(k=="nearEdge")}\n'+(M.here/'clearance_edge.metal').read_text()+'\n'+mark)
    t('ClearCert c=clearTrace(reinterpret_cast<device const uint*>(b),anchor,q,CLEAR_BUDGET);',
      'EdgeProof c=edgeSeed(reinterpret_cast<device const uint*>(b),anchor,q);')
    t('reinterpret_cast<device ClearCert*>(cell.edge)','reinterpret_cast<device EdgeProof*>(cell.edge)')
    span('    ClearRead firstClear=', '        // Clear launch audit','''    EdgeProof edge={};
    if(!shape&&!a.inside){
        if(g.domainId){
            device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);
            device const DomainCell &cell=reinterpret_cast<device const DomainCell*>(b+g.atlas[0]+2*tiles)[light*tiles+g.domainId-1];
            if(cell.n==13)edge=*reinterpret_cast<device const EdgeProof*>(cell.edge);
        }
''')
    span('            bool yes=clearUse(', '        if(answer==3)continue;', '''            bool yes=edge.a.w==1&&edgeAccept(edge,edgeSegment(a.origin,seg));
            // Clear answer audit
            if(yes)answer=answer==3?0:1;
        }
''')

def instrument(e,oracle):
    verify.counters(e)
    def f(a,b):M.edit(e,'domain.metal',a,b)
    h=(M.here/'clearance_audit.metal').read_text().split('inline uint clearWhy')[0]
    if oracle:h+=(M.here/'clearance_edge_audit.metal').read_text()
    marker='inline float3 domainResponse('
    f(marker,h+'\n'+marker)
    if oracle:f('        // Clear launch audit','        edgeAudit(scene,g.atlas,a,light,edge);')
    f('            // Clear answer audit','''            if(dot(a.N,w)>0&&dot(a.plane,a.V)*dot(a.plane,w)>=0&&length(seg)>.0006f){
                bool actual=bandClear(scene,a.origin,seg);
                clearBin(a,1+uint(yes),actual,yes&&!actual);
                if(yes)clearBin(a,3,length(a.origin-edge.a.xyz)>.00021f,answer==3);
            }''')
    M.cached_build(['sh',e/'build.sh'],check=True)

def bins(scene,k,raw):
    out=np.zeros((64,3),dtype='int64')
    for row in re.findall(r'^clear (.*)$',raw,re.M):
        b,*v=map(int,row.split());out[b]+=v
    need(out[1,1]>0,'no sites')
    for i in np.nonzero(out[:,1])[0]:log('edge',scene,k,i,*out[i])

def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=('town','second'))
    p.add_argument('action',choices=['time','check','stages','oracle','dry'])
    p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    p.add_argument('--modes',nargs='+',choices=['o','batch','gap','edge','nearEdge'])
    p.add_argument('--orders',type=int,choices=[1,2],default=2)
    a=p.parse_args()
    need(M.comparison.fingerprint(run.files(a.src)).startswith('4c11174ae76a0ce7'),'source drift')
    oracle=a.action in ('oracle','dry')
    if not a.modes:a.modes=[('nearEdge' if a.scene=='town' else 'edge')] if oracle else ['o','edge','nearEdge']
    if oracle and set(a.modes)-{'edge','nearEdge'}:p.error('oracle needs an edge route')
    if a.action=='check' and a.modes[0]!='o':p.error('check needs o first')
    M.setup(d,a.scene,['N64'],a.src)
    frames=run.load(d/'track.json')
    run.put(d/'pair.json',[frames[i] for i in (0,6)])
    run.put(d/'four.json',[frames[i] for i in (0,1,5,6)])
    for k in a.modes:
        e=d/k;shutil.copytree(d/'engine',e);patch_edge(e,k)
        run.MODES[k]=flags(64,k)
        if oracle:
            instrument(e,True)
            if a.action=='oracle':bins(a.scene,k,invoke(d,e,k,d/('oracle'+k)))
        elif a.action=='check':
            y,_=pair(d,e,k,'im'+k)
            if k=='o':base=y
            reach_sector.diff(a.scene,k,y,base)
            if k in ('edge','nearEdge'):
                instrument(e,False)
                z,raw=pair(d,e,k,'audit'+k)
                reach_sector.diff(a.scene,k+' audit',z,y)
                bins(a.scene,k,raw)
    if a.action=='time':timed(d,a)
    if a.action=='stages':stages(d,a)
if __name__=='__main__':sys.exit(scratch.managed(main))
