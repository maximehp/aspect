"""Run World GPU lowerings. All generated changes live in a disposable copy."""
import sys
sys.dont_write_bytecode=True
import payable as p
from payable import M,s,need,scratch,here
old=p.patch
was=p.own
# Uppercase X,J,W for detached, two-pass and lane-grouped.
kinds='XJWhntuvwozHFdagij245N9LP'
def lower(e,k):
    if k[0] not in kinds:return old(e,k)
    n=int(k[1:]);v=k[0]
    import execution_schedule
    if v in 'uvN9':
        if v in 'v9':
            import shutil
            shutil.rmtree(e)
            shutil.copytree(e.parent/'G',e)
            if v=='9':
                import survivor_lower
                survivor_lower.ordinary_cluster(e,n)
        execution_schedule.ordinary(e,v,n)
        if v=='9':
            M.edit(e,'world.metal','    ExecPoint v=points[id];','    g.sampleID=id;ExecPoint v=points[id];')
        if v=='N':execution_schedule.ordinary_wave(e)
        return
    if v=='o':
        need(n<=256,'prior width')
        s.b.patch(e,'response');s.b.repair(e);s.transform(e,'O'+k[1:])
        M.edit(e,'beams.metal','    uint domainId;','    uint domainId,positiveKey;')
        M.edit(e,'world.metal','    beams.domainId=1+','    beams.positiveKey=uint(h.clip.x)+3840*uint(h.clip.y);\n    beams.domainId=1+')
        return execution_schedule.lower(e,v,n)
    old(e,'Q'+k[1:] if v=='w' else ('R'  if n>256 else '_')+k[1:])
    if v=='2':
        # Retain connected outline expressions. The already guarded
        # whole-domain law reads them exactly as in O. If incomplete,
        # tileSet declines any outline it cannot represent and pays rays.
        M.edit(e,'domain_tile.metal','++i;continue;uint state=outlineCell','uint state=outlineCell')
        M.edit(e,'contour.metal','count+vars.size>10','count+vars.size>62')
    if v in 'htz2':
        # Let the small exact Boolean classifier run before reverting to
        # the wider candidate projection. Keep one-sided evidence on spill.
        M.edit(e,'domain_tile.metal','if(n>=256){n-=256;if(n)return 0;}','if(n>=256)n-=256;')
        # Encoded outlines take their own branch above the face test.
        M.edit(e,'domain_tile.metal','if(key.z==1){','if(key.z==1||!spill){')
    if v=='t':
        M.edit(e,'domain_tile.metal','if(incomplete){for(uint j=0;j<seeds;j++)cell.edge[j]=saved[j];\n                    cell.reserved.z=0;cell.n=13;', 'if(incomplete){cell.reserved.x=count;cell.n=13;')
        M.edit(e,'domain_tile.metal','if(key.z==1||!spill){','if(true){')
    if v=='H':
        M.edit(e,'world.metal','    float3 plane=cross(px,py);\n#ifdef BEAM_SIDE','    if(quad_is_helper_thread())return 0;\n    float3 plane=cross(px,py);\n#ifdef BEAM_SIDE')
    if v in 'na':
        M.edit(e,'domain.metal','return price(a,bank,open,','return float3(float(liveCount(open))/EMITTER_COUNT); // return price(a,bank,open,')
    if v in 'XJWwzFdagij245LP':
        execution_schedule.lower(e,v,n)
        if v=='g':execution_schedule.compact(e)
        if v in 'LP':execution_schedule.strips(e,240 if v=='L' else 720)
        if v=='5':execution_schedule.fullscreen(e)
        if v=='i':
            M.edit(e,'domain.metal','    uint tried=0,last=0,lead=0,strength=0;', '    return float3(float(liveCount(open)),float(liveCount(u.dark)),float(liveCount(u.possible)))/EMITTER_COUNT;\n    uint tried=0,last=0,lead=0,strength=0;')
        if v=='j':
            M.edit(e,'world.metal','    float3 direct=0;\n    for(uint i=0;i<uint(a.lightCount);++i)','    float3 direct=.01f*(abs(float3(v.n))+abs(float3(v.v))+abs(float3(v.plane))+abs(float3(v.p))+float3(v.diffuse)+float3(v.f0)+v.aa);\n    for(uint i=0;i<0u;++i)')
        if v=='F':
            import execution_queue
            execution_queue.lower(e,n)
        if v=='d':
            M.edit(e,'world.mm','threadsPerThreadgroup:MTLSizeMake(8,8,1)','threadsPerThreadgroup:MTLSizeMake(32,1,1)')
def install():
    s.__doc__="""Direct-only native World execution trials. Use X256 for deferred strict, L256 for 240-row storage, _256 for prior strict, o256 and O256 for deferred and fragment prior O, u256 and v256 for conventional dense and adaptive. See EXECUTION_RUN.md for all local names. Example: second --modes X256 --still 1 --plate /tmp/new-image.png"""
    import execution_replay
    execution_replay.install()
    prepare=p.prepare
    def setup(d,a,modes):
        # The disposable builder uses a case-sensitive prefix for a
        # handful of roots. Decline conflicting local pairs even on APFS.
        names=[k.casefold() for k in modes if p.own(k) or p.wide(k)]
        need(len(set(names))==len(names),'Run case-only plus aliases (e.g. N and n) separately')
        track=prepare(d,a,modes+(['G256'] if any(k[0] in 'v9' for k in modes) and 'G256' not in modes else []))
        for k in modes:
            if k[0] in 'uvN9':p.run.MODES[k]=s.p.p.options(('S' if k[0] not in 'v9' else 'G')+k[1:])
        return track
    p.prepare=setup
    p.patch=lower
    p.own=lambda k:k[0] in kinds or was(k)
if __name__=='__main__':
    install()
    if len(sys.argv)>1 and sys.argv[1]=="images":
        del sys.argv[1]
        import execution_images
        raise SystemExit(scratch.managed(execution_images.main))
    p.install()
    raise SystemExit(scratch.managed(s.main))
