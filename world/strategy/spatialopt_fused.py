"""Conditional full-source dispatch and compact hinge identity."""
def lower(e,M):
    # Keep the original learned traversal as an emergency route only.
    def edit(x,y):M.edit(e,'domain_tile.metal',x,y)
    edit('    spOld(a,b,bank,tid);\n    spGather(b,tid,a.light[tid.y].xyz,a.lampOptions[tid.y].w);','''    uint base=as_type<uint>(b[0].x);
    device DomainCell &cell=reinterpret_cast<device DomainCell*>(b+base+2*tiles)[tid.y*tiles+tid.x];
    cell.n=13;cell.reserved=0;
    if(b[base+2*tid.x].w==0){cell.n=11;cell.law.state=0;return;}
    spGather(b,tid,a.light[tid.y].xyz,a.lampOptions[tid.y].w);
    if(cell.law.state.x==0)spOld(a,b,bank,tid);''')
    edit('        if(shellReject(v,x,D,B,r,eps,shell))continue;', '''        if(shellReject(v,x,D,B,r,eps,shell))continue;
        if(domainCompileFace(v,x,D,B,r,eps)==2){cell.n=12;c.state.x=3;return;}''')
    edit('    if(!c.state.x)return;', '    if(c.state.x!=1)return;')
    # A compact per-edge integer survives welding. Metadata for audit
    # is produced separately so the paid path carries only sign identity.

def compact(e,M):
    M.edit(e,'domain.h','''                for(unsigned j=0;j<f.v.size();j++){
                    unsigned a=f.v[j],b=f.v[(j+1)%f.v.size()];''','''                data.resize(data.size()+(f.v.size()+3)/4);
                for(unsigned j=0;j<f.v.size();j++){
                    unsigned a=f.v[j],b=f.v[(j+1)%f.v.size()];''')
    M.edit(e,'domain.h','                    data.push_back(float4{word(key),0,0,0});','                    data[addr+f.v.size()+j/4][j%4]=word(key);')
    M.edit(e,'domain_tile.metal','v[count+i].x','v[count+i/4][i%4]')

def detached(e,M,k):
    import execution_schedule as schedule
    n=int(k[1:])
    if k[0] in 'SG':schedule.ordinary(e,'o' if k[0]=='S' else 'v',n)
    else:
        M.edit(e,'beams.metal','    uint domainId;','    uint domainId,positiveKey;')
        M.edit(e,'world.metal','    beams.domainId=1+','    beams.positiveKey=uint(h.clip.x)+3840*uint(h.clip.y);\n    beams.domainId=1+')
        schedule.lower(e,'o',n)

def tile(e,M,w,h,detached):
    x=3840//w;y=2160//h
    assert x*w==3840 and y*h==2160
    M.edit(e,'occupied.h','bank=240*135',f'bank={x}*{y}')
    def edit(a,b):M.edit(e,'domain_tile.metal',a,b)
    edit('tiles=240*135',f'tiles={x}*{y}')
    edit('uint2(tid%240,tid/240)*16',f'uint2(tid%{x},tid/{x})*uint2({w},{h})')
    edit('j=lane;j<256;j+=32',f'j=lane;j<{w*h};j+=32')
    edit('uint2(j%16,j/16)',f'uint2(j%{w},j/{w})')
    M.edit(e,'world.metal','uint(h.clip.x)/16+240*(uint(h.clip.y)/16)',f'uint(h.clip.x)/{w}+{x}*(uint(h.clip.y)/{h})')
    if detached:M.edit(e,'world.metal','xy.x/16+240*(xy.y/16)',f'xy.x/{w}+{x}*(xy.y/{h})')
    # Publication quadrant remains a hint, unrelated to the safety box.
