"""Defer demand proposals until burial or overflow. Keep ten normal slots."""
from pathlib import Path
import moment as M
here=Path(__file__).parent
def patch(e,name):
    edit=lambda f,x,y:M.edit(e,f,x,y)
    def before(f,x,y):edit(f,x,y+'\n'+x)
    def after(f,x,y):edit(f,x,x+'\n'+y)
    d='domain.metal';t='domain_tile.metal'
    before(t,'    uint page=tid.y*tiles+tid.x;', '    uint4 saved[4]={};')
    edit(t,'        count=seeds;', '''        count=seeds;
        for(uint j=0;j<seeds;j++)saved[j]=cell.edge[j];
        count=0;''')
    edit(t,'            cell.reserved.y++;i=next;continue;', '''            cell.reserved.y++;cell.reserved.z=saved[0].x;i=next;continue;''')
    edit(t,'''            bool known=false;
            for(uint j=0;j<seeds;j++)known|=cell.edge[j].x==ptr;
            if(known){++i;continue;}''','''            if(v.active&&saved[0].x==ptr){cell.reserved.z=ptr;++i;continue;}''')
    recover='''for(uint j=0;j<seeds;j++)cell.edge[j]=saved[j];
                    cell.reserved.z=0;cell.n=13;return;'''
    edit(t,'                    cell.n=13;return;', '                    '+recover)
    before(t,'    cell.n=count+(incomplete?16:0);','    if(incomplete){'+recover+'}')
    after(t,'    bool failed=incomplete||spill;', '''    uint anchor=cell.reserved.z;
    if(anchor)n++;''')
    edit(t,'        uint4 key=cell.edge[j];','''        uint4 key;
        if(anchor&&j==n-1)key=uint4(anchor,as_type<uint>(p[anchor+1].w),1,0);
        else key=cell.edge[j];''')
    # The learned edge is available to discovery and re-evaluated as a
    # whole face by the reader when needed. Never add unrelated contacts
    # to an otherwise complete aperture. This avoids capacity competition.
    if name=='late':return
    before(d,'inline float3 domainResponse(', (here/'progress_head.metal').read_text())
    a=(e/d).read_text()
    x=a.index('                auto hit=pick.intersect(ray(a.origin,seg/len',a.index('#if SOURCE_METHOD==33\n                bool known='))
    x=a.index('                auto hit=pick.intersect(ray(a.origin,seg/len',x+1)
    y=a.index('\n#endif',x)
    edit(d,a[x:y],'''                if(pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none)continue;''')
    edit(d,'    if(g.primaryClear&&!shape)publishContact(g,light,lead,strength);','')
    edit(d,'    uint lead=0,strength=0;\n    uint2 skip=0;uint last=0;','')
    edit(d,'    float3 sum=0;\n    #pragma clang loop unroll(disable)\n    for(uint j=0;j<EMITTER_COUNT;j++){',
         '''    float3 sum=0;
    uint2 skip=0;
    if(g.primaryClear&&!shape&&!a.inside){
        skip=headContacts(scene,g,a,radius,light,m,sum);
        if(all(skip==uint2(~0u)))return sum/float(EMITTER_COUNT);
    }
    #pragma clang loop unroll(disable)
    for(uint j=0;j<EMITTER_COUNT;j++){''')
    if name=='response':
        edit('policy.metal','#define REDUCE_MATERIAL 0','#define REDUCE_MATERIAL 1')
        # The new material path reuses the earlier clear integral and
        # conditional complete rule only. Do not split ordinary fallback.
        edit(d,'if(shape!=2&&EMITTER_COUNT>=16&&a.nv>.04f)','if(shape==1&&EMITTER_COUNT>=16&&a.nv>.04f)')
