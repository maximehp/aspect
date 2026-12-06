"""Join actual unblocked hardware endpoints to the independent clearance producer."""
from pathlib import Path
import moment as M
here=Path(__file__).parent
def patch(e):
    edit=lambda f,x,y:M.edit(e,f,x,y)
    def before(f,x,y):edit(f,x,y+'\n'+x)
    def after(f,x,y):edit(f,x,x+'\n'+y)
    t='domain_tile.metal';d='domain.metal';w='world.metal';h='domain.h';host='world.mm'
    after(h,'    id<MTLBuffer> history;','    id<MTLBuffer> reports;double travel=0;')
    after(h,'        memset(history.contents,0,history.length);','''        reports=[dev newBufferWithLength:size_t(slots())*lights*176 options:MTLResourceStorageModeShared];
        check(reports!=nil,@"proof allocation");
        memset(reports.contents,0,reports.length);''')
    edit(h,'(unsigned long)history.length','(unsigned long)(history.length+reports.length)')
    before(h,'        for(auto &r:roots){\n            float3 shift=b[r.batch].d.offset.xyz;', '        float change=0;')
    before(h,'            d[r.shift].xyz=shift;', '            change=std::max(change,length(shift-d[r.shift].xyz));')
    before(h,'        for(unsigned i=end;i-->top;)', '        travel+=double(change)*1.00001;d[0].z=float(travel);')
    after(h,'        [e setBuffer:history offset:0 atIndex:2];','        [e setBuffer:reports offset:0 atIndex:3];')
    after(host,'            [enc setFragmentBuffer:beams.domain.history offset:0 atIndex:27];','            [enc setFragmentBuffer:beams.domain.reports offset:0 atIndex:24];')
    after('beams.metal','uint quadrant;','    device float4 *reports;bool writer;')
    before(w,' device atomic_uint *history [[buffer(27)]],',' device float4 *reports [[buffer(24)]],')
    after(w,'    beams.history=history;','    beams.reports=reports;beams.writer=all((uint2(h.clip.xy)&3u)==2u);')
    before(t,'kernel void domainCells(', (here/'clearance.metal').read_text()+'\n'+(here/'progress_joint.metal').read_text())
    before(t,'#ifndef ASPECT_CLEARANCE','#define CLEAR_REFINE 1')
    before(t,'        else{c.info.xyz=uint3(3,ptr,group);return c;}', '        else if(!skipFace&&!c.info.y)c.info.yz=uint2(ptr,group);')
    before(t,'device atomic_uint *bank [[buffer(2)]],','device float4 *reports [[buffer(3)]],')
    after(t,'        count=seeds;', '''        compileLight(reports+11*page,b,p,a.light[tid.y].xyz,r,seeds?cell.edge[0].xy:uint2(0));''')
    before(d,'    bool smooth=!a.inside', '''    LearnedLight lit={};
    device float4 *record=g.reports+11*(light*tiles+g.domainId-1);
    if(g.primaryClear&&!shape&&!a.inside){
        prepareLight(record,reinterpret_cast<device const float4*>(g.atlas),a,radius,lit);
        if(lit.complete){m=lit.excluded;shape=m.size?2:1;}
    }
    bool stored=false;''')
    edit(d,'            if(len>.0006f){\n                intersector<triangle_data,instancing> pick;', '''            bool admitted=lightAdmits(lit,a.origin,seg);
            if(len>.0006f&&!admitted){
                intersector<triangle_data,instancing> pick;''')
    after(d,'                    voteContact(id,lead,strength);\n                    continue;\n                }',
          '                if(g.primaryClear&&g.writer&&!stored&&radius>0){saveLight(record,a.origin,(seg-D)/radius);stored=true;}')
