"""Native paid integration and inline diagnostic. See POSITIVE.md."""
import sys
sys.dont_write_bytecode=True
import argparse,shutil
from pathlib import Path
import surviving as s
from surviving import p,run,need,M,log,scratch
here=Path(__file__).parent
# clear, partial, allowed width, edge budget, signed repair count, global floor
bounds=dict(enclosed=.02)
routes=dict(
    jetpartial=(0,1,.11,4,0,0),
    freepartial=(0,1,.11,4,0,0),
    jetarconly=(1,1,.11,4,0,0),
    jetlate=(1,1,.11,4,0,0),
    jetarc=(1,1,.11,4,0,0),
    arc=(1,1,.11,4,0,0),
    jet=(1,1,.11,4,0,0),
    jetonly=(1,1,.11,4,0,0),
    jetwide=(1,1,.3,4,0,0),
    stream=(0,0,.11,4,0,0),
    combined=(1,1,.11,4,0,0),
    auto=(1,1,.11,4,0,0),
    curve=(1,1,.11,4,0,0),
    curvedonly=(0,1,.11,4,0,0),
    enclosed=(1,1,.11,4,0,0),
    clear=(1,0,.11,4,0,0),
    partial=(0,1,.11,4,0,0),
    disk=(1,1,.11,4,0,0),
    lean=(1,1,.11,1,0,0),
    strict=(1,1,.02,4,32,1),
    repair=(1,1,.11,4,8,1),
    local=(1,1,.11,4,8,0),
    wide=(1,1,.3,4,0,0),
    noop=(0,0,.11,0,0,0))
remaining={'direct':(0,64,0),'dual':(1,64,0),'signed':(1,64,8),'half':(1,32,8),'direct32':(0,32,0),'direct256':(0,256,0),'signed256':(1,256,16)}
for name in remaining:routes[name]=(0,0,.11,4,0,0)
def source(name):return (here/('positive'+name+'.metal')).read_text()
def patch(e,k,audit=False):
    cfg=routes[k];names='CLEAR PART WIDTH EDGES COUNT FLOOR'.split()
    header=''.join(f'#define POS_{n} {v}'+('f' if n=='WIDTH' else '')+'\n' for n,v in zip(names,cfg))
    mark='inline float3 domainResponse('
    tolerance=bounds.get(k,0.)
    need(not (tolerance and cfg[4]),'never select by sampled residual')
    code=header+f'#define POS_BOUND {tolerance:.9e}f\n'+source('')+source('_world')+'\n'
    if k.startswith('jet'):
        code=code.replace('// Conditional World lowering.',source('_jet')+'\n// Conditional World lowering.')
        code='#define POS_JET 1\n'+code
    if k in ('auto','combined') or k.startswith('jet'):code='#define POS_KEEP 1\n'+code
    if k=='freepartial':
        # Deliberately wrong dark result, retaining shape and admission.
        code='#define POS_KEEP 1\n'+code.replace('        z.reason=5;', '        z.route=2;return z;\n        z.reason=5;')
    if k in ('arc','jetarc','jetpartial','jetarconly'):
        import positive_packed as pp
        old=(here/'fair.metal').read_text()
        body=pp.curve()
        helper=old[:old.index('inline float3 fairGauge(')]
        helper+=old[old.index('inline bool nominalOpen('):old.index('// Same ambiguity bands')]
        helper+=old[old.index('inline bool merged('):old.index('template<uint Panels,uint Radial,uint Count>\ninline float3 snapRule')]
        helper+=body[:body.index('template<uint Panels> inline PosMom curvedEdge(')]
        helper+=body[body.index('template<uint Panels> inline PosMom curvedOnce('):body.index('template<uint Panels,uint Fan> inline float3 posFan(')]
        code=code.replace('// Conditional World lowering.',helper+'\n// Conditional World lowering.')
        code='#define POS_ARC 1\n'+code
    if k in ('curve','curvedonly'):
        helper=source('_curve').split('// Insert the existing')[0]+source('_single')
        code=code.replace('// Conditional World lowering.',helper+'\n// Conditional World lowering.')
        code='#define POS_SINGLE 1\n'+code
    if k in remaining:
        dual,n,r=remaining[k]
        code+=f'#define POS_REMAIN 1\n#define POS_DUAL {dual}\n#define POS_QUOTA {n}\n#define POS_MATERIAL {r}\n'
        code+=(here/'survivor_face.metal').read_text()+source('_remaining')
    if k in ('stream','combined','jet','jetwide','jetarc','jetlate'):code+=source('_stream')
    if k=='jetlate':code+=source('_late')
    hook='    // Instrumentation hook.'
    if audit:
        import positive_audit
        positive_audit.patch(e,mark,hook,code)
    else:
        M.edit(e,'domain.metal',mark,code+mark)
        M.edit(e,'domain.metal',hook,'''    PosDecision z={};
#ifdef POS_REMAIN
    if(!shape&&g.primaryClear)z=posRemaining(scene,g,a,radius,m,light,true);
#else
    z=posChoose(scene,a,radius,shape,m);
#endif
    if(z.route)return z.value;''')
    if k in ('stream','combined','jet','jetwide','jetarc','jetlate'):
        import positive_stream
        positive_stream.patch(e,audit,k=='jetlate')
def main(d):
    t=argparse.ArgumentParser(description=__doc__)
    t.add_argument('scene',choices=['town','second','sponza'])
    t.add_argument('--packet',type=Path)
    for k in ['smoke','modes','audit','images','stages']:t.add_argument('--'+k,default='')
    t.add_argument('--table',type=Path)
    t.add_argument('--plate',type=Path)
    t.add_argument('--frames',type=int,default=4)
    t.add_argument('--orders',type=int,choices=(1,2),default=2)
    t.add_argument('--relative',type=float,default=.02,help='custom relative enclosure, zero uses the empirical width screen')
    t.add_argument('--edges',type=int,choices=range(5),default=4,help='custom maximum number of mask edges')
    t.add_argument('--correction',type=int,default=0,help='custom signed residual budget, requires --relative 0')
    a=t.parse_args()
    need(0<=a.relative<1 and 0<=a.correction<=2048,'invalid precision controls')
    bounds['custom']=a.relative;routes['custom']=(1,1,.11,a.edges,a.correction,1)
    keys=list(dict.fromkeys(' '.join([a.smoke,a.modes,a.audit,a.images,a.stages]).split()))
    older={"y256","z256"};a.bands=4;a.secondary=False
    need(keys and all(k in routes or k in older or k in ('H64','S64','N64') for k in keys),'unknown route')
    track,xy=p.prepare(d,a,['H64']+[k for k in keys if k in ('S64','N64')])
    for k in keys:
        e=s.path_for(d,k)
        shutil.copytree(p.exe(d,k if k not in routes and k not in older else 'H64').parent,e)
        if k in older:run.MODES[k]=run.MODES["H64"];s.patch(e,k,a)
        if k in routes:
            run.MODES[k]=run.MODES['H64'];patch(e,k)
    p.exe=lambda d,k:s.path_for(d,k)/'world'
    poses=(0,1,2,3) if a.scene=='sponza' else (0,1,5,6)
    frames=run.load(d/'track.json');run.put(d/'track.json',[frames[track.index(i)] for i in poses])
    log('power',p.p.power())
    for k in a.smoke.split():log(k,s.launch(d,s.path_for(d,k),k,'smoke'+k,1)[-220:])
    if a.modes:
        ordered=a.modes.split();rows={k:dict(scene=a.scene) for k in ordered}
        p.timing(d,a,ordered,poses,rows,{});log('frames',rows)
    if a.stages:
        s.pa.exe=p.exe
        rows=s.pa.stages(d,a.stages.split(),a)
        if a.table:M.table(a.table.with_name(a.table.stem+'_stages.csv'),rows)
    for k in a.audit.split():
        import positive_audit
        positive_audit.measure(d,k)
    if a.images:
        need('freepartial' not in a.images.split(),'invalid black diagnostic for images')
        import positive_reference
        a.radius=1;a.secondary=False
        rows=positive_reference.measure(d,a,poses,xy,frames)
        if a.table:M.table(a.table.with_name(a.table.stem+'_image.csv'),rows)
    log('power',p.p.power())
if __name__=='__main__':sys.exit(scratch.managed(main))
