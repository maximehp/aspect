"""Adapt the previous strict sign replay to one detached compute consumer."""
from payable import M,need
def install():
    import domain_counts as dc
    prior=dc.instrument
    def apply(e):
        if 'kernel void executeLight' not in (e/'world.metal').read_text():return prior(e)
        need('queueFinish' not in (e/'world.metal').read_text() and 'deliverLight' not in (e/'world.metal').read_text(),'audit scalar detached only')
        M.edit(e,'world.mm','if(resolve){[enc setFragmentTexture:owners atIndex:12];[enc setFragmentBuffer:records offset:0 atIndex:28];}', 'if(resolve)[enc setFragmentTexture:owners atIndex:12];\n        if(resolve)[enc setFragmentBuffer:records offset:0 atIndex:29];')
        M.edit(e,'world.metal','ExecPoint *receivers [[buffer(28)]]','ExecPoint *receivers [[buffer(29)]]')
        prior(e)
        M.edit(e,'world.mm','[e setTexture:owners atIndex:0];','[e setBuffer:queryCounts offset:0 atIndex:10];[e setTexture:owners atIndex:0];')
        M.edit(e,'world.metal','device const ExecPoint *points [[buffer(8)]]','device atomic_uint *counts [[buffer(10)]],device const ExecPoint *points [[buffer(8)]]')
        M.edit(e,'world.metal','BeamReader g={atlas,','BeamReader g={counts+64*65536,counts+64u*(xy.x%256u+256u*(xy.y%256u)),atlas,')
    dc.instrument=apply
