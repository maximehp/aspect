"""Compile spatial visibility and material response into disposable World builds."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import argparse,re,shutil
import survivor as v
from survivor import M,run,p,need,log,scratch
here=Path(__file__).parent
# Sites per lane, launch guard fusion, hinge closure, response tolerance.
variants=dict(
    a=(1,0,0,0),b=(1,1,0,0),c=(1,1,1,0),d=(2,1,1,0),
    e=(2,1,1,.002),f=(2,1,0,.002),g=(1,1,0,.002),
    h=(1,0,0,0),i=(1,1,0,0),j=(2,1,0,.002),k=(1,1,1,.002),
    l=(2,1,1,.002),m=(2,1,1,.002),n=(2,1,1,.002),o=(2,1,1,.002),
    p=(2,1,1,.002),q=(2,1,1,.002),r=(1,1,1,0),s=(1,1,1,0),t=(1,0,0,0),u=(1,1,0,0),
    v=(2,1,1,.002),w=(2,1,1,0),x=(1,0,0,0),y=(2,1,1,0),z=(1,1,1,.002),
    A=(1,0,0,.002),V=(1,0,0,.002),J=(1,0,0,.002),
    B=(2,1,1,.002),C=(2,1,1,.002),D=(2,1,1,.002),E=(2,1,1,.002),F=(2,1,1,0),I=(2,1,1,.002),K=(2,1,1,.002))
def own(k):return k[0] in variants and k[1:] in ('32','64','128','256')
def exe(d,k):return d/('spatial'+k)/'world' if own(k) or k.startswith('Z') else v.exe(d,k)
def read(name):return (here/name).read_text()
def patch(e,k,capacity=128,tolerance=None):
    batch,guard,hinge,tol=variants[k[0]];n=int(k[1:])
    if tolerance is not None and tol:tol=tolerance
    ring=k[0] in 'hijkmoqsvwxEIVJK'
    if ring:
        import spatialopt_rings
        need(n in (64,256),'ring counts')
        spatialopt_rings.lower(e,M)
        if k[0] in 'vwxIJK':spatialopt_rings.descendants(e,M)
        if k[0] in 'hx':
            v.pa.build(e);return
    if k[0] in 'AVJ':
        import spatialopt_events
        source=read('payable.metal')
        basis=source[source.index('inline float4 node('):source.index('struct Lobe')]
        mark='inline float3 surviving('
        M.edit(e,'domain.metal',mark,f'#define SP_TOL {tol:.8e}f\n'+basis+read('spatialopt_fit.metal')+'\n'+mark)
        if tol:spatialopt_events.clear(e,M,k,ring)
        v.pa.build(e);return
    words=2 if k[0] in 'vwI' else n//32;batch=min(words,batch)
    size=192+16+4*16+capacity*4+16*words+6*16
    if k[0].isupper():size+=capacity+16*((20*words+15)//16)
    defines=dict(RING=int(ring),N=words,MAX=capacity,BATCH=batch,GUARD=guard,HINGE=hinge,FIT=int(tol>0))
    code=''.join(f'#define SP_{key} {value}\n' for key,value in defines.items())+f'#define SP_TOL {tol:.8e}f\n'
    head,kernel=read('spatialopt.metal').split('// CUT')
    if k[0] in 'lmnopqrstuvwyzBCDEFIK':
        kernel=read('reach_shell.metal')+kernel
        kernel=kernel.replace('    float3 l=D-r-pad,h=D+r+pad;', '    ReachShell shell=shellAt(D,B,r,pad*4);')
        kernel=kernel.replace('domainBox(low.xyz-x-B-pad,high.xyz-x+B+pad,l,h)','shellNode(low.xyz-x,high.xyz-x,B,D,r,pad*4,shell)')
        kernel=kernel.replace('        if(abs(t)>u&&!domainCompileFace(v,x,D,B,r,eps))continue;', '        if(shellReject(v,x,D,B,r,eps,shell))continue;')
    if k[0] in 'nopqrstuvwyzBCDEFIK':
        kernel=kernel.replace('cond=spGuard(c,n*s,t*s+eps,B);','''float margin=3e-7f*(1+length(x)+length(v[0].xyz)+length(o))
                      +2e-6f*(length(A)+length(B))*(1+length(e)*length(f)/L);
            cond=spGuard(c,n*s,t*s+margin,B);''')
    if ring:kernel=kernel.replace('// SP_RING_OPS',read('spatialopt_ring.metal'))
    host='world.mm';h='domain.h';t='domain_tile.metal';d='domain.metal'
    def edit(f,x,y):M.edit(e,f,x,y)
    def before(f,x,y):edit(f,x,y+'\n'+x)
    def after(f,x,y):edit(f,x,x+'\n'+y)
    if hinge:
        before(h,'        for(auto &entry:objects){','        unsigned nextSide=1;')
        before(h,'            auto leaf=[&](unsigned,Face &f)->unsigned{','            std::map<std::pair<unsigned,unsigned>,unsigned> side;')
        anchor='                data[addr].w=word(f.v.size());sides+=f.v.size();return addr;'
        before(h,anchor,'''                for(unsigned j=0;j<f.v.size();j++){
                    unsigned a=f.v[j],b=f.v[(j+1)%f.v.size()];
                    auto id=side.emplace(std::minmax(a,b),nextSide);
                    if(id.second)nextSide++;
                    unsigned key=id.first->second*2+(a>b);
                    data.push_back(float4{word(key),0,0,0});
                }''')
    else:
        kernel=kernel.replace('key=as_type<uint>(v[count+i].x)^uint(rev);','')
    edit(h,'32+192*lights',f'32+{size}*lights')
    after(h,'id<MTLComputePipelineState> bounds,cells;','    id<MTLComputePipelineState> spatial;')
    after(host,'beams.domain.cells=compute(@"domainCells");','                beams.domain.spatial=compute(@"spatialBands");')
    after(h,'        [e dispatchThreads:MTLSizeMake(slots(),a.lightCount,1) threadsPerThreadgroup:MTLSizeMake(64,1,1)];','''        [e memoryBarrierWithScope:MTLBarrierScopeBuffers];
        [e setComputePipelineState:spatial];
        [e dispatchThreadgroups:MTLSizeMake(slots(),a.lightCount,1) threadsPerThreadgroup:MTLSizeMake(32,1,1)];''')
    edit(t,'struct DomainCell {uint n;',code+head+'struct DomainCell {SpatialLaw law;uint n;')
    before(t,'kernel void domainBounds(',f'static_assert(sizeof(DomainCell)=={size},"layout");')
    # Separate old early returns from the new, independent gather.
    path=e/t;s=path.read_text();i=s.index('kernel void domainCells(');j=s.index('){',i)+1
    declaration=s[i:j]
    inner=re.sub(r'\s*\[\[.*?\]\]','',declaration).replace('kernel void domainCells','inline void spOld')
    s=s[:i]+inner+s[j:]
    path.write_text(s+'\n'+kernel+'\n'+declaration+'''{
    spOld(a,b,bank,tid);
    spGather(b,tid,a.light[tid.y].xyz,a.lampOptions[tid.y].w);
}
''')
    basis=read('payable.metal');basis=basis[basis.index('inline float4 node('):basis.index('struct Lobe')]
    before(d,'inline float3 surviving(',basis+read('spatialopt_fit.metal')+read('spatialopt_read.metal'))
    before(d,'    uint last=0,lead=0,strength=0;','    spApply(scene,g,a,radius,light,live,sum);')
    import spatialopt_fused as fused
    if hinge:fused.compact(e,M)
    if k[0] in 'pqrstuvwyz':fused.lower(e,M)
    if k[0] in 'vwI':spatialopt_rings.parents(e,M)
    if k[0]=='K':spatialopt_rings.children(e,M)
    if k[0].isupper():
        import spatialopt_events
        spatialopt_events.lower(e,M,k,bool(tol))
    v.pa.build(e)
def prepare(d,a,keys):
    plain=list(dict.fromkeys(k.removeprefix('Z') for k in keys))
    controls=list(dict.fromkeys('O'+k[1:] if own(k) else k for k in plain))
    track,xy=v.prepare(d,a,controls)
    for k in plain:
        if own(k):
            src='O'+k[1:];e=exe(d,k).parent
            shutil.copytree(exe(d,src).parent,e)
            patch(e,k,a.capacity,a.tolerance);run.MODES[k]=run.MODES[src]
    for k in keys:
        if k.startswith('Z'):
            import spatialopt_fused
            e=exe(d,k).parent
            shutil.copytree(exe(d,k[1:]).parent,e)
            spatialopt_fused.detached(e,M,k[1:]);v.pa.build(e)
            run.MODES[k]=run.MODES[k[1:]]
    if a.tile!='16x16':
        import spatialopt_fused
        for k in keys:
            e=exe(d,k).parent
            need(own(k.removeprefix('Z')) and k.removeprefix('Z')[0] not in 'hxAVJ','resize spatial paths only')
            spatialopt_fused.tile(e,M,*map(int,a.tile.split('x')),k.startswith('Z'))
            v.pa.build(e)
    p.exe=v.a.exe=exe
    return track,xy
def main(d):
    t=argparse.ArgumentParser(description=__doc__)
    t.add_argument('scene',choices=('town','second','sponza','first'))
    t.add_argument('--packet',type=Path)
    t.add_argument('--build-only',action='store_true',help='populate only the disposable batch native build cache')
    t.add_argument('--modes',default='')
    t.add_argument('--stages',default='')
    t.add_argument('--audit',default='')
    t.add_argument('--cross',action='store_true')
    t.add_argument('--images',default='')
    t.add_argument('--capacity',type=int,choices=(32,128,512),default=128,help='maximum stored candidate faces before fallback')
    t.add_argument('--tolerance',type=float,help='override relative lobe screen on fitted routes, zero disables approximation')
    t.add_argument('--fine',action='store_true',help='extra independent quadrature checks in spatial audit')
    t.add_argument('--tile',choices=('16x16','8x8','8x16','32x16'),default='16x16')
    t.add_argument('--show',default='O64 p64 q64')
    t.add_argument('--plate',type=Path)
    t.add_argument('--table',type=Path)
    t.add_argument('--frames',type=int,default=4)
    t.add_argument('--orders',type=int,choices=(1,2),default=2)
    t.add_argument('--audit-frames',type=int,default=2)
    a=t.parse_args();a.radius=1;a.secondary=False
    need(a.tolerance is None or 0<=a.tolerance<=1,'relative tolerance')
    keys=list(dict.fromkeys(' '.join((a.modes,a.stages,a.audit,a.images)).split()))
    track,xy=prepare(d,a,keys)
    if a.build_only:return
    rows={k:dict(scene=a.scene,tile=a.tile,capacity=a.capacity,tolerance=a.tolerance,build=v.comparison.fingerprint(run.files(exe(d,k).parent))) for k in keys}
    receipt={};p.p.verify_receipts(receipt)
    if a.modes:p.timing(d,a,a.modes.split(),track,rows,receipt)
    if a.stages:
        import spatialopt_phases
        spatialopt_phases.measure(d,a.stages.split(),a)
    if a.audit:
        import spatialopt_check
        v.write(a,'audit',spatialopt_check.measure(d,a.audit.split(),a))
    if a.images:
        import spatialopt_image
        spatialopt_image.compare(d,xy,a)
if __name__=='__main__':sys.exit(scratch.managed(main))
