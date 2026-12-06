"""Diagnostic builds only. Count source events and active groups, compare actual delivery."""
import re,shutil,os
from PIL import Image
from payable import M,s,run,need,np
events='launch ray exact covered proposal fit repair word row face segment hit'.split()
def count(e,k):
    need(k=='_256','Only fragment strict lane probes. Compute instrumentation failed on this compiler.')
    h='world.mm';m='world.metal';b='beams.metal'
    def host(a,z):M.edit(e,h,a,z)
    host('    int triangles=0,draws=0,submitted=0;','    id<MTLBuffer> census;int triangles=0,draws=0,submitted=0;')
    host('owners=texture(MTLPixelFormatR32Uint,W,H);','owners=texture(MTLPixelFormatR32Uint,W,H);census=[dev newBufferWithLength:32400*32*4 options:MTLResourceStorageModeShared];')
    host('auto cb=engine.encode(interactive','memset(engine.census.contents,0,engine.census.length);auto cb=engine.encode(interactive')
    host('if(engine.arcs.jobs)engine.reportArcs(cb);','''if(engine.arcs.jobs)engine.reportArcs(cb);
        for(unsigned j=0;j<24;j++){
            uint64_t val=0;
            for(unsigned u=0;u<32400;u++)val+=static_cast<unsigned*>(engine.census.contents)[32*u+j];
            printf("event%u=%llu\\n",j,val);
        }''')
    host('if(resolve)[enc setFragmentTexture:owners atIndex:12];','if(resolve){[enc setFragmentTexture:owners atIndex:12];[enc setFragmentBuffer:census offset:0 atIndex:28];}')
    M.edit(e,m,'fragment float4 shade(GradIn h [[stage_in]],','fragment float4 shade(GradIn h [[stage_in]],device atomic_uint *census [[buffer(28)]],')
    M.edit(e,m,'    beams.history=history;', '    beams.tally=census+(beams.domainId-1)*32;beams.history=history;')
    if os.getenv('EXEC_LIGHT')=='1':
        # One register pair per launch. Only one SIMD predicate in the
        # traversal loop. Publish totals once on exit. No extra resources
        # in the proof, bank, coefficient or material functions.
        M.edit(e,b,'device atomic_uint *history; uint quadrant;','device atomic_uint *history,*tally; uint quadrant;')
        d='domain.metal'
        M.edit(e,d,'    DomainMask m={};\n    uint shape=a.inside?', '    uint paid=0,vectors=0;\n    DomainMask m={};\n    uint shape=a.inside?')
        old='auto hit=pick.intersect(ray(a.origin,v/l'
        M.edit(e,d,old,'if(!quad_is_helper_thread())'+'{paid++;vectors+=uint(simd_is_first());}'+old)
        old='    if(g.primaryClear&&!shape)publishContact'
        M.edit(e,d,old,'    if(paid){\n        atomic_fetch_add_explicit(g.tally+2,paid,memory_order_relaxed);\n        atomic_fetch_add_explicit(g.tally+3,vectors,memory_order_relaxed);\n    }\n'+old)
        s.pa.build(e)
        return
    # All counters reside in the first participating lane's tile. Only
    # global sums are meaningful. One pixel group may span several tiles.
    M.edit(e,b,'struct BeamReader {','''inline void mark(device atomic_uint *t,uint slot){
        FILTER
        uint n=simd_sum(1u);
        if(simd_is_first()){
            atomic_fetch_add_explicit(t+2*slot,n,memory_order_relaxed);
            atomic_fetch_add_explicit(t+2*slot+1,1u,memory_order_relaxed);
        }
    }
    struct BeamReader {'''.replace('FILTER','if(quad_is_helper_thread())return;'))
    M.edit(e,b,'device atomic_uint *history; uint quadrant;','device atomic_uint *history,*tally; uint quadrant;')
    d=e/'domain.metal';src=d.read_text()
    def mark(name,ptr='g.tally'):return f'mark({ptr},{events.index(name)});'
    def add(anchor,name,ptr='g.tally',instead=None):
        nonlocal src
        need(anchor in src,'missing '+anchor)
        src=src.replace(anchor,mark(name,ptr)+(anchor if instead is None else instead))
    add('uint shape=a.inside?', 'launch')
    src=src.replace('struct DiskBank {','struct DiskBank {device atomic_uint *tally;').replace('DiskBank bank={reinterpret_cast','DiskBank bank={g.tally,reinterpret_cast')
    add('for(uint k=0;k<SW;k++)b.w[k]&=bank.p','row','bank.tally')
    add('auto hit=pick.intersect(ray(a.origin,v/l','ray')
    add('if(tried++<HINTS','hit')
    add('LiveSet covered=blockedBy','proposal')
    add('float3 v=sourceSegment(a,t.x','segment')
    add('PositiveSupport v=faceSet(p+key.x','face')
    src=src.replace('costExact(SourceCap a,','costExact(DiskBank bank,SourceCap a,').replace('costExact(a,open)','costExact(bank,a,open)')
    add('sum+=sourceBRDF(a,direction(a,node(j)))','exact','bank.tally')
    add('Lobe p=fit(a);','fit','bank.tally')
    add('diff+=sourceBRDF(a,direction(a,v))','repair','bank.tally')
    src=src.replace('selected(device const float4 *basis','selected(DiskBank bank,device const float4 *basis').replace('selected(basis,b)','selected(bank,basis,b)').replace('selected(second,b)','selected(bank,second,b)')
    add('m+=basis[257','word','bank.tally')
    d.write_text(src)
    s.pa.build(e)

def report(d,e,k,n,lanes):
    t=d/'measure';shutil.copytree(e,t)
    if lanes:count(t,k)
    else:s.pa.split(t)
    raw=s.a.invoke(d,t,k,n,'measured','--capture' if lanes else '--stages')
    def numbers(key):return np.array(re.findall(key+r'=([0-9.]+)',raw),float)
    r=dict(n=n)
    if lanes:
        for j,name in enumerate(events):
            a,b=(int(numbers('event'+str(2*j+i)).sum()) for i in range(2))
            if a:r[name]=a
            if b:r[name+'Groups']=b
        base=run.invoke(e/'world',d/'sphere',k,n,0,d/'reference',range(n),frames=d/'track.json')
        peak=diff=0
        for i in range(n):
            with Image.open(d/'measured'/f'{i:06d}.png') as im:
                z=np.abs(np.array(im.convert('RGB'),dtype='i2')-base[i]).max(2)
            peak=max(peak,int(z.max()));diff+=np.count_nonzero(z)
        r.update(changed=diff,peak=peak)
        shutil.rmtree(d/'reference')
    else:
        for key in 'camera_ms discover_ms coverage_gpu_ms pack_gpu_ms class_gpu_ms tail_ms sparse dense'.split():
            x=numbers(key)
            if len(x):need(len(x)==n,key);r[key]=round(x.mean(),6)
        frames=run.read(d/'measured'/'frames.csv')
        for key in 'map_gpu_ms return_gpu_ms gpu_ms'.split():r[key]=round(np.mean([float(f[key]) for f in frames]),6)
        for key in 'width maximum static'.split():
            x=numbers(' '+key)
            if len(x):r[key]=' '.join(map(str,x.astype(int)))
    shutil.rmtree(d/'measured');shutil.rmtree(t)
    return r
