"""Native positive response experiments. Transform disposable World copies only."""
import sys
sys.dont_write_bytecode=True
import os,shutil
from pathlib import Path
import survivor as s
from survivor import M,np,need,run,log,scratch
here=Path(__file__).parent
# walk visits, basis (0 exact per site, 1 subtract, 2 exposed, 3 automatic),
# signed correction attempts, maximum paid hit proposals.
# These are local study labels. See PAYABLE_RUN for the exact variants.
plans=dict(b=(768,0,0,3),c=(768,3,4,3),f=(0,3,4,3),p=(0,0,0,3),
           r=(0,3,4,3),k=(0,3,4,3),m=(0,0,0,3),L=(0,3,4,3))
tiles=dict(r=62,k=126,m=62)
groups={'D':0,'B':0,'C':4}
shared=set('x67=0_QUTBCVZRIKMDEAY')
for key in shared:
    response={'7':0,'Q':0,'I':1,'K':2}.get(key,3)
    plans[key]=(0,response,4,3)
    tiles[key]=30 if key=='M' else 62
orig=s.prepare
oldexe=s.exe
def own(k):return k[0] in plans
def wide(k):return int(k[1:])>256
def exe(d,k):
    return d/('plus'+k)/'world' if own(k) or wide(k) else oldexe(d,k)
def patch(e,k):
    n=int(k[1:])
    walk,response,corr,hints=plans[k[0]]
    need(n<=256 or k[0] in '=QZRAY','use bounded-page high modes')
    need(n>=8 and not n&(n-1) and n<=2048 and corr<=n,'power of two width')
    shift=int(os.getenv('POSITIVE_SHIFT','0'))
    need(0<=shift<2**32,'uint shift')
    defs=dict(SEARCH_LIMIT=walk,RESPONSE=response,CORRECT=corr,HINTS=hints,SHIFT=str(shift)+'u')
    s.b.patch(e,'response');s.b.repair(e);s.transform(e,'O'+str(min(256,n)))
    M.edit(e,'beams.metal','    uint domainId;','    uint domainId,positiveKey;')
    M.edit(e,'world.metal','    beams.domainId=1+','    beams.positiveKey=uint(h.clip.x)+3840*uint(h.clip.y);\n    beams.domainId=1+')
    M.edit(e,'domain.h','        memcpy(data.data()+start,masks.data(),masks.size()*4);',
           '        memcpy(data.data()+start,masks.data(),masks.size()*4);\n'+(here/'payable.h').read_text())
    if k[0] in tiles:
        import payable_tiles
        payable_tiles.extend(e,M,tiles[k[0]])
    if n>256:
        M.edit(e,'domain.h','constexpr unsigned N=256,W=','constexpr unsigned N='+str(n)+',W=')
        M.edit(e,'world.mm','policy==4&&emitterCount==256','policy==4&&emitterCount=='+str(n))
    if k[0] in shared:payable_tiles.shared(e,M)
    if k[0]=='T':
        M.edit(e,'domain_tile.metal','        seeds=learn(p,recent,0,o,B,D,r,4*pad,cell,v);','        seeds=0;')
    path=e/'domain.metal'
    src=path.read_text()
    src=src[:src.index('inline uint chooseSite(')]
    path.write_text(''.join(f'#define {x} {y}\n' for x,y in defs.items())+src+(here/'payable.metal').read_text())
    if k[0] in shared:
        M.edit(e,'domain.metal','inline float4 node(',(here/'payable_shared.metal').read_text()+'inline float4 node(')
        M.edit(e,'domain.metal','            addBits(u.dark,initialDark','            u=tileSet(g,a,radius,light,bank);\n            addBits(u.dark,initialDark')
    if k[0] in '67':
        M.edit(e,'domain.metal','inline PositiveSupport faceSet(',(here/'payable_depth.metal').read_text()+'inline PositiveSupport faceSet(')
        M.edit(e,'domain.metal','intersectDisk(b.dark,bank,a,N,h','depthCut(b.dark,bank,a,N,h')
        M.edit(e,'domain.metal','intersectDisk(no,bank,a,-N','depthCut(no,bank,a,-N')
    if k[0]=='L' or k[0] in shared-{'x'}:
        M.edit(e,'domain.metal','inline float3 price(', """inline bool eligible(SourceCap a){
    float span=sqrt(2*a.cap);
    float3 v=a.V+a.k;
    float h=max(0.f,length(v-dot(v,a.N)*a.N)-span);
    float t=max(.1f,1+dot(a.k,a.V));
    float floor=a.aa+(1-a.aa)*h*h/(2*(t+span));
    return !a.inside&&a.cap<=.18f*floor*t&&dot(a.N,a.d)>sqrt(a.r2)&&
        sign(dot(a.plane,a.V))*dot(a.plane,a.d)>sqrt(a.r2)*length(a.plane);
}
inline float3 price(""")
        src=path.read_text();i=src.index('    bool narrow=');j=src.index('        return costExact',i)
        src=src[:i]+'    if(n<=4+CORRECT||!eligible(a))\n'+src[j:]
        if k[0] in groups:
            import payable_local
            src=payable_local.lower(e,M,n,src,groups[k[0]])
        path.write_text(src)
    if k[0] in '0_VIKMLDE':
        import payable_quad
        need(n<=256,"quadratic width")
        payable_quad.lower(e,M,.005 if k[0] in '_DE' else .05)
    if n>256 or k[0] in 'ZRAY':
        need(n>=64 and k[0] not in groups,"streamed width")
        import payable_stream
        payable_stream.lower(e,M)
        if k[0] in "ZRAY":payable_stream.tensor_pages(e,M,.005 if k[0] in "RAY" else .05)
    if k[0] =='V':payable_tiles.compact(e,M)
    if k[0]=="E":payable_tiles.cap(e,M,here)
    if k[0] in "AY":payable_tiles.whole(e,M)
    if k[0]=="Y":payable_tiles.polar64(e,M)
def prepare(d,args,modes):
    controls=[k for k in modes if not own(k) and not wide(k)]
    if any(wide(k) and k.startswith('G') for k in modes):controls.append('G256')
    track,xy=orig(d,args,list(dict.fromkeys(controls)))
    for k in modes:
        if not (own(k) or wide(k)):continue
        e=exe(d,k).parent
        shutil.copytree(d/('G' if k.startswith('G') else 'engine'),e)
        if own(k):
            patch(e,k)
            run.MODES[k]=s.p.p.options('M'+k[1:])+(' --empty-history' if k[0]=='U' else '')
        else:
            need(k[0] in 'SG','wide comparator')
            run.MODES[k]=s.p.p.options(k)
        if wide(k):
            M.edit(e,'world.mm','emitterCount<=256','emitterCount<=2048')
            M.edit(e,'world.mm','takes 1..256 sphere','takes 1..2048 sphere')
        s.pa.build(e)
    s.p.exe=s.a.exe=exe
    return track,xy

def install():
    import sphere_lights
    ref=s.p.f.finite.common.ref
    a=ref.adapter
    ref.adapter=lambda:sphere_lights.explicit(a())
    ext=s.p.p.x
    b=ext.adapter
    def sphere(*args,**kw):
        src=b(*args,**kw)
        return src if 'use_soft_falloff=False' in src else sphere_lights.explicit(src)
    ext.adapter=sphere
    s.exe=exe;s.prepare=prepare
    import survivor_audit
    old=survivor_audit.measure
    def measure(d,keys,args):
        need(not any(k.startswith("Y") for k in keys),"use A for whole proof audit before changing its integral")
        import payable_audit
        rows={}
        controls=[k for k in keys if not own(k)]
        if controls:rows.update(old(d,controls,args))
        return payable_audit.measure(d,[k for k in keys if own(k)],args,rows)
    survivor_audit.measure=measure

if __name__=='__main__':
    install()
    if len(sys.argv)>1 and sys.argv[1]=='linear':
        del sys.argv[1]
        import survivor_linear
        raise SystemExit(scratch.managed(survivor_linear.main))
    else:raise SystemExit(scratch.managed(s.main))
