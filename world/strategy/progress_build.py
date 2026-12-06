"""Source transforms confined to temporary World copies. No archived images."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import moment as M
here=Path(__file__).parent
# All results come from the normal camera and current state.
modes={'bank':1,'seed':5,'immediate':7,'joint':9,'integral':10,'late':11,'head':12,'local':13,'response':14,'conditional':15}
def patch(e,name):
    M.need(e.resolve()!=(M.run.WORLD/'engine').resolve(),'scratch only')
    mode=modes[name]
    def edit(f,x,y):M.edit(e,f,x,y)
    def before(f,x,y):edit(f,x,y+'\n'+x)
    def after(f,x,y):edit(f,x,x+'\n'+y)
    host='world.mm';h='domain.h';t='domain_tile.metal';w='world.metal';d='domain.metal'
    before(host,'    bool saveDepth=false,','    bool freshProgress=false;')
    after(host,'        else if([k isEqual:@"--no-glass"])noGlass=true;', '        else if([k isEqual:@"--empty-history"])freshProgress=true;')
    before(host,'        engine.update(poses[index],ed);double updated=us();',
           '        if(freshProgress){auto &m=engine.beams.domain;memset(m.history.contents,0,m.history.length);'+
           ('memset(m.reports.contents,0,m.reports.length);' if name=='joint' else '')+'}')
    before(host,'    engine.policy=policy;', '    printf("empty_history=%d\\n",freshProgress?1:0);')
    edit(host,'if((policyTile()||policy==3||policy==6)&&emitterCount>=32){','check(policy==4&&emitterCount==64,@"progress needs 36/64 and policy 4");{')
    before(host,'                beams.domain.cores=valid;', '                check(valid,@"disjoint aligned index ranges required");')
    after(host,'            [enc setFragmentBuffer:beams.atlas offset:0 atIndex:14];','            [enc setFragmentBuffer:beams.domain.history offset:0 atIndex:27];')
    before(h,'    bool propose=false;','    id<MTLBuffer> history;')
    after(h,'        [e setComputePipelineState:cells];','        [e setBuffer:history offset:0 atIndex:2];')
    # Resolve a welded interior key back to its current translation slot
    # without another indirection per original triangle. The second vertex
    # w was unused. Thread the unique group via its subtree root.
    after(h,'            r.shift=data.size()-1;', '''            unsigned first=bits(data[r.shift].w);
            for(unsigned i=first;i<bits(nodes[first].lo.w);i++){
                unsigned q=bits(nodes[i].hi.w);
                if(q&&!(q&0x40000000u))data[q+1].w=word(r.shift);
                // A contour replaces an internal node index only.
            }''')
    before(h,'            unsigned start=data.size();\n            data[0].x=word(start);','            check(links.size()<0x04000000u,@"progress needs < 2^26 triangle IDs");')
    after(h,'        check(atlas!=nil,@"domain allocation");','''        history=[dev newBufferWithLength:size_t(slots())*lights*32 options:MTLResourceStorageModeShared];
        check(history!=nil,@"progress allocation");
        memset(history.contents,0,history.length);
        printf("progress_bytes=%lu\\n",(unsigned long)history.length);''')
    after('beams.metal','    uint domainId;','    device atomic_uint *history; uint quadrant;')
    before(w,' device const uint *atlas [[buffer(14)]],',' device atomic_uint *history [[buffer(27)]],')
    after(w,'    beams.domainId=1+uint(h.clip.x)/16+240*(uint(h.clip.y)/16);','    beams.history=history;beams.quadrant=((uint(h.clip.x)>>3)&1u)|((uint(h.clip.y)>>2)&2u);')
    edit(t,'uint2 tid [[thread_position_in_grid]]){','device atomic_uint *bank [[buffer(2)]],uint2 tid [[thread_position_in_grid]]){')
    before(t,'kernel void domainCells(', (here/'progress_cells.metal').read_text())
    after(t,'    cell.n=11;\n    bool incomplete=false;', '''    uint page=tid.y*tiles+tid.x;
    device atomic_uint *votes=bank+8*page;
    device uint4 *recent=reinterpret_cast<device uint4*>(votes+4);
    uint4 keep=*recent;
    for(uint j=0;j<4;j++){
        uint next=atomic_exchange_explicit(votes+j,0u,memory_order_relaxed);
        if(next)keep[j]=next;
    }
    *recent=keep;
    cell.reserved=0;
    Burial v={};
    uint seeds=0;
    {
        seeds=learn(p,recent,0,o,B,D,r,4*pad,cell,v);
        cell.reserved.x=seeds;
        if(seeds==12){cell.n=12;return;}
        count=seeds;
    }''')
    after(t,'        if(!domainBox(low.xyz-x-B-pad,high.xyz-x+B+pad,l,h)){i=next;continue;}', '''        if(PROGRESS!=5&&v.active&&buried(v,low.xyz-x,high.xyz-x,4*pad)){
            cell.reserved.y++;i=next;continue;
        }''')
    before(t,'            uint k=domainCompileFace(p+ptr,x,D,B,r,pad);','''            bool known=false;
            for(uint j=0;j<seeds;j++)known|=cell.edge[j].x==ptr;
            if(known){++i;continue;}''')
    edit(t,'    if(n==11||n==13)return 0;', '''    if(n==11)return 0;
    bool spill=n==13;
    if(spill){n=cell.reserved.x;if(!n)return 0;}''')
    edit(t,'    bool failed=incomplete;','    bool failed=incomplete||spill;')
    edit(d,'        if(!shape)return policyResidual(scene,g,a,radius,m,bounded,light);','')
    edit('policy.metal','#define REDUCE_MATERIAL (OPTICAL_POLICY==1 || OPTICAL_POLICY==2 || OPTICAL_POLICY==4 || OPTICAL_POLICY==6)','#define REDUCE_MATERIAL 0')
    before(d,'inline float3 domainResponse(', (here/'progress_reader.metal').read_text())
    before(d,'    float3 sum=0;\n    #pragma clang loop unroll(disable)\n    for(uint j=0;j<EMITTER_COUNT;j++){','    uint lead=0,strength=0;')
    edit(d,'                if(pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none)continue;', '''                auto hit=pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255);
                if(hit.type!=intersection_type::none){
                    uint batch=g.starts[hit.instance_id]+hit.geometry_id;
                    uint id=g.b[batch].first/3+hit.primitive_id+1;
                    voteContact(id,lead,strength);
                    continue;
                }''')
    before(d,'    return sum/float(EMITTER_COUNT);','    if(g.primaryClear&&!shape)publishContact(g,light,lead,strength);')
    # Load mode with shader text to share byte-identical native builds.
    shader=e/d
    shader.write_text('#define PROGRESS '+str(mode)+'\n'+shader.read_text())
    import progress_extend
    progress_extend.patch(e,name)
    M.cached_build(['sh',e/'build.sh'],check=True)

def repair(e):
    """Use the displaced two-sided residual sweep on simple apertures too."""
    edit='bool simple=m.size==1||(m.size==2&&m.truth==0xeeee);'
    M.edit(e,'domain.metal',edit+'\n                if(simple){','bool simple=false;\n                if(simple){')
