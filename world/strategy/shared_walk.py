"""Source transformation for the single-walk overflow experiment, World 36."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
from collections import defaultdict
import moment as M
from reach_residual import retain

def masks(box=False):
    bits=defaultdict(int)
    for k in range(32):
        s=[-1 if (k>>2)&(1<<i) else 1 for i in range(3)]
        corner=k%4
        for i in range(3):
            if corner==3 or i!=corner:
                v=tuple(x if j!=i else 0 for j,x in enumerate(s))
            else:v=tuple(x if j==i else 0 for j,x in enumerate(s))
            bits[v]|=1<<k
    assert len(bits)==18
    assert all(sum((b>>k)&1 for b in bits.values())==3 for k in range(32))
    lines=[]
    for v,b in sorted(bits.items()):
        coeff=''.join(('+v.' if x==1 else '-v.')+a for x,a in zip(v,'xyz') if x)
        if box:coeff+=''.join('-a.'+u for x,u in zip(v,'xyz') if x)
        factor='*.7071067811865475f' if sum(map(abs,v))==2 else ''
        lines.append(f'    if(h+({coeff}){factor}<=0)result&=0x{~b&0xffffffff:08x}u;')
    return '\n'.join(lines)
def patch(e,k):
    if k in ('H','o'):return
    if k=='bare' or k in interventions:intervention(e,k);return
    if k=='lean':
        patch(e,'clip');lean(e);return
    if k in ('clip','shell','cap'):
        patch(e,'prune');clip(e,k);return
    if k in ('cursor','deep','prune'):
        patch(e,'fine')
        frontier(e,k!='deep',k=='prune',1920 if k=='deep' else 640)
        return
    if k in ('fine','slab'):
        patch(e,'tight')
        precision(e)
        if k=='slab':slab(e)
        return
    if k in ('tight','pack','wide'):
        patch(e,'hold')
        pack(e,dict(tight=2,pack=8,wide=16)[k])
        return
    M.edit(e,'domain.metal','#if SOURCE_METHOD>=44 && SOURCE_METHOD<=46','#define POLICY_WALK 1\n#if SOURCE_METHOD>=44 && SOURCE_METHOD<=46')
    retain(e)
    if k=='prefix':return
    M.need(k in ('build','tile','stream','scalar','hold'),'unknown shared walk mode')
    def t(a,b):M.edit(e,'domain_tile.metal',a,b)
    def f(a,b):M.edit(e,'domain.metal',a,b)
    body=(M.here/'shared_walk.metal').read_text().replace('    // Vertex masks',masks())
    helpers,reader=body.split('// Reader follows')
    caps=(M.here/'reach_sector.metal').read_text().split('// Consumer follows')[0]
    config=f'#define SECTORS 32\n#define WALK_SCALAR {int(k=="scalar")}\n#define WALK_HOLD {int(k=="hold")}\n'
    t('kernel void domainCells',config+caps+helpers+'\nkernel void domainCells')
    t('uint n;uint3 reserved;','uint n,held,h0,h1;uint4 reserved;')
    t('    cell.n=11;\n    bool incomplete=false;', '''    cell.n=11;
    cell.held=0;
    bool spill=false;
    uint unknown=0,full=0;
    bool incomplete=false;''')
    t('                    cell.n=13;return;','''                    spill=true;
                    uint before=unknown,dark=full;
                    walkFace(p+ptr,x,D,B,r,pad,unknown,full);
#if WALK_HOLD
                    // Spend two existing padding slots on the widest
                    // early restrictions. Re-evaluate at actual launches.
                    if(cell.held<2&&popcount(unknown&~before)>=8){
                        if(cell.held==0){cell.h0=ptr;cell.reserved.z=group;}
                        else{cell.h1=ptr;cell.reserved.w=group;}
                        cell.held++;unknown=before;full=dark;
                    }
#endif
                    if((unknown|full)==~0u)break;
                    ++i;continue;''')
    # Preserve the prefix control and mark any subsequently discovered
    # complete blockage as a spill result, including for counter replays.
    t('if(state==2){cell.n=12;return;}','if(state==2){if(spill){full=~0u;unknown=0;break;}cell.n=12;return;}')
    t('if(k==2){cell.n=12;return;}','if(k==2){if(spill){full=~0u;unknown=0;break;}cell.n=12;return;}')
    t('    cell.n=count+(incomplete?16:0);','''    if(spill){
        cell.n=13;
        cell.reserved.xy=uint2(incomplete?~full:unknown,full);
    }else cell.n=count+(incomplete?16:0);''')
    if k=='build':return
    f('uint size,truth;','uint size,truth;uint unknown,full,overflow;')
    f('// collective begin\n#if defined(ARC_MODE)||defined(ARC_CLEAR)',reader+'\n// collective begin\n#if defined(ARC_MODE)||defined(ARC_CLEAR)') if '// collective begin' in (e/'domain.metal').read_text() else f('inline float3 domainResponse(',reader+'\ninline float3 domainResponse(')
    # Preserve the original helper for complete and one-sided predicates.
    f('uint answer=remap?shape:sampleSupport(shape,m,seg);','uint answer=remap?shape:walkSupport(shape,m,seg,D,radius);')
    t('    if(suffix)n=10;', '''    if(suffix){n=10;m.overflow=1;m.unknown=cell.reserved.x;m.full=cell.reserved.y;}''')
    t('            if(!state)failed=true;\n            j+=','            if(!state){failed=true;if(suffix)m.unknown=~m.full;}\n            j+=')
    if k=='tile':
        fail='if(suffix)m.unknown=~m.full;'
    else:
        fail='if(suffix&&(m.unknown|m.full)!=~0u)walkFace(p+key.x,x,D,0,r,pad,m.unknown,m.full);'
    t('            if(!state)failed=true;\n        }else{','            if(!state){failed=true;'+fail+'}\n        }else{')
    t('if(m.size>=4){failed=true;continue;}','if(m.size>=4){failed=true;'+fail+'continue;}')
    t('    return failed?0:m.size?2:1;', '''#if WALK_HOLD
    if(suffix)for(uint j=0;j<cell.held;j++){
        uint4 key=uint4(j?cell.h1:cell.h0,j?cell.reserved.w:cell.reserved.z,1,0);
        float3 x=o-p[key.y].xyz;
        uint state=domainFace(p+key.x,x,D,r,pad,m);
        if(state==3)return 3;
        if(!state){'''+fail+'''}
    }
#endif
    return failed?0:m.size?2:1;''')

def pack(e,n):
    # Two deferred identities fit in padding. A larger fixed reservoir
    # charges its actual allocation and requires rebuilding the host.
    def t(a,b):M.edit(e,'domain_tile.metal',a,b)
    file=e/'domain_tile.metal'
    def replace(begin,end,new):
        s=file.read_text();i=s.index(begin);j=s.index(end,i)
        t(s[i:j],new)
    if n>2:
        t('uint4 edge[10];','uint4 edge[10];uint4 extra[%d];'%n)
        M.edit(e,'domain.h','32+192*lights','32+%d*lights'%(192+16*n))
    mark='kernel void domainCells'
    t(mark,f'#define WALK_SLOTS {n}\n'+(M.here/'shared_pack.metal').read_text()+'\n'+mark)
    t('    bool spill=false;','    WalkPack pool={};\n    bool spill=false;')
    replace('                    uint before=unknown','                    if((unknown|full)', '''                    uint maybe=0,hit=0;
                    walkFace(p+ptr,x,D,B,r,pad,maybe,hit);
                    full|=hit;unknown&=~full;
                    walkInsert(pool,ptr,group,maybe,unknown,full);
''')
    save='cell.extra[cell.held++]=item;' if n>2 else '''
            if(cell.held==0){cell.h0=item.x;cell.reserved.z=item.y;}
            else{cell.h1=item.x;cell.reserved.w=item.y;}
            ++cell.held;'''
    t('        cell.n=13;', '''        for(uint j=0;j<WALK_SLOTS;j++){
            uint4 item=pool.slot[j];
            if(!(item.z&~(unknown|full))||incomplete)continue;
            '''+save+'''
        }
        cell.n=13;''')
    if n>2:
        t('uint4 key=uint4(j?cell.h1:cell.h0,j?cell.reserved.w:cell.reserved.z,1,0);','''uint4 key=cell.extra[j];
        if(!(key.z&~(m.unknown|m.full)))continue;''')
    t('    if(suffix)for(uint j=0;j<cell.held;j++){','''    if(suffix)for(uint j=0;j<cell.held;j++){
        if((m.unknown|m.full)==~0u)break;''')

def precision(e):
    # The endpoint envelope covers a reconstructed sphere root. It
    # cannot move the origin across a launch plane. Keep position and
    # normal conditioning, without paying root error at that end.
    def t(a,b):M.edit(e,'domain_tile.metal',a,b)
    t('    // A hit can cross','''    float3 products=abs(u.yzx*v.zxy)+abs(u.zxy*v.yzx);
    float launch=max(2e-6f,pad-2e-6f*length(D))
        +2e-6f*(dot(abs(N),abs(x)+abs(p[0].xyz)+B)+dot(abs(a)+B,products)/scale);
    // A hit can cross''')
    t('if(s*h< -width-err)','if(s*h< -width-launch)')
    t('uint fixed=s*h>width+err+','uint fixed=s*h>width+launch+')

def slab(e):
    def t(a,b):M.edit(e,'domain_tile.metal',a,b)
    t('uint4 edge[10];','uint4 edge[10];float4 slabs[4];')
    M.edit(e,'domain.h','32+192*lights','32+256*lights')
    t('kernel void domainCells',(M.here/'shared_slab.metal').read_text()+'\nkernel void domainCells')
    t('    WalkPack pool={};','    WalkPack pool={};WalkSlabs family={};')
    t('                    walkInsert(pool,ptr,group,maybe,unknown,full);','''                    if(!slabJoin(family,p+ptr,x,B,pad,maybe&~(unknown|full)))
                        walkInsert(pool,ptr,group,maybe,unknown,full);''')
    t('        cell.n=13;', '''        for(uint j=0;j<2;j++){cell.slabs[2*j]=family.a[j];cell.slabs[2*j+1]=family.b[j];}
        cell.n=13;''')
    t('    if(suffix)for(uint j=0;j<cell.held;j++){','''    if(suffix&&(m.unknown|m.full)!=~0u)for(uint j=0;j<2;j++){
        float4 b=cell.slabs[2*j+1];
        if(slabBits(b)&~(m.unknown|m.full))
            m.unknown|=slabRead(cell.slabs[2*j],b,o-X,D,r,pad)&~m.full;
    }
    if(suffix)for(uint j=0;j<cell.held;j++){''')

def frontier(e,cursor,prune,limit):
    def t(a,b):M.edit(e,'domain_tile.metal',a,b)
    mark='kernel void domainCells'
    t(mark,(M.here/'shared_front.metal').read_text()+'\n'+mark)
    tail='unknown|=walkTail(b,i,stop,resume,end,x,o,B,D,r,pad,~(unknown|full));' if cursor else 'incomplete=true;'
    t('if(++visited>640){incomplete=true;break;}',f'''if(++visited>(spill?{limit}u:640u)){{
            if(!spill)incomplete=true;
            else {{{tail}}}
            break;
        }}''')
    if prune:
        mark='        if(!domainBox(low.xyz-x-B-pad,high.xyz-x+B+pad,l,h)){i=next;continue;}'
        t(mark,mark+'''
        if(spill&&!(walkBox(low.xyz-x,high.xyz-x,B,D,r,pad,~(unknown|full)))){i=next;continue;}''')

def clip(e,k):
    def t(a,b):M.edit(e,'domain_tile.metal',a,b)
    # Keep the full bitset returned by the separating plane test. Apply
    # its negative result to the possible footprint even on partial hits.
    mark='        if(spill&&!(walkBox(low.xyz-x,high.xyz-x,B,D,r,pad,~(unknown|full)))){i=next;continue;}'
    t(mark,'''        uint reach=~(unknown|full);
        if(spill){
            reach=walkBox(low.xyz-x,high.xyz-x,B,D,r,pad,reach);
            if(!reach){i=next;continue;}
        }''')
    t('                    spill=true;', '''                    if(!spill)reach=walkBox(low.xyz-x,high.xyz-x,B,D,r,pad,reach);
                    spill=true;''')
    t('                    walkInsert(pool,ptr,group,maybe,unknown,full);',
      '                    walkInsert(pool,ptr,group,maybe&reach,unknown,full);')
    if k=='clip':return
    shell=(M.here/'shared_shell.metal').read_text().replace('    // Vertex masks',masks(True))
    t('inline uint walkBox(',shell+'\ninline uint walkBox(')
    mark='    float3 gap=abs(c)-a-B;'
    t(mark,'''    keep&=~shellOutside(c-D,a,r-.0006f-16*pad-8*walkTol(D,r));
    if(!keep)return 0;
'''+mark)
    if k=='cap':
        s=(e/'domain_tile.metal').read_text()
        t(s[s.index(mark):s.index('// Preorder skip')],'    return keep;\n}\n')
    mark='    uint bit=1u<<sectorIndex(q);'
    M.edit(e,'domain.metal',mark,'''    float len=length(q);
    if(!(len>0)||dot(q,D)>(.0003f+walkTol(D,radius)-radius)*len)return 0;
'''+mark)

def lean(e):
    # Same residual measure. Predicate truth masks are periodic in all
    # unused sign bits. Zero-initialization gives a zero truth table
    # for the empty mask. Keep work in registers through the final vote.
    s=(e/'domain.metal').read_text()
    i=s.index('    if(!m.overflow||shape)return sampleSupport')
    j=s.index('\n}',i)
    M.edit(e,'domain.metal',s[i:j],'''    if(!m.overflow||shape)return sampleSupport(shape,m,seg);
    float4 v=float4(dot(m.edge[0],seg),dot(m.edge[1],seg),
                    dot(m.edge[2],seg),dot(m.edge[3],seg));
    uint index=uint(v.x>=0)+2*uint(v.y>=0)+4*uint(v.z>=0)+8*uint(v.w>=0);
    bool dark=((m.truth>>index)&1u)!=0&&m.size!=0;
    bool tie=any((abs(v)<=2e-6f*length(seg))&(uint4(0,1,2,3)<m.size));
    float3 q=seg-D;
    uint bit=1u<<sectorIndex(q);
    bool sector=abs(length(q)-radius)<=walkTol(D,radius);
    uint answer=select(1u,0u,(m.unknown&bit)!=0);
    answer=select(answer,3u,(m.full&bit)!=0);
    return select(select(select(0u,answer,sector),3u,dark),0u,tie);''')

interventions={'made':1,'retry':2,'proved':3}
def intervention(e,k):
    """Same shell builder. bare compiles out delivery. Three others
    share shader and host source and differ by one atlas header word."""
    tile=e/'domain_tile.metal'
    if k=='bare':
        original=(e/'domain.metal').read_text()
        oldTile=tile.read_text()
        retain(e)
        prefix=tile.read_text().split('inline uint domainRead(')[1]
        tile.write_text(oldTile)
        patch(e,'shell')
        (e/'domain.metal').write_text(original)
        tile.write_text(tile.read_text().split('inline uint domainRead(')[0]+'inline uint domainRead('+prefix)
        return
    patch(e,'shell')
    M.edit(e,'domain.h','        nodes[0].lo.w=word(top);','''        const char *control=getenv("ASPECT_SHARED_CONTROL");
        check(control&&atoi(control)>=1&&atoi(control)<=3,@"missing shared control");
        nodes[0].hi.x=word(unsigned(atoi(control)));
        printf("shared_control=%d\\n",atoi(control));
        nodes[0].lo.w=word(top);''')
    M.edit(e,'domain_tile.metal','m.full=cell.reserved.y;}', '''m.full=cell.reserved.y;
        if(g.atlas[4]==1){m.unknown=~0u;m.full=0;}
    }''')
    mark='uint answer=remap?shape:walkSupport(shape,m,seg,D,radius);'
    M.edit(e,'domain.metal',mark,mark+'\n        if(m.overflow&&answer==1&&g.atlas[4]==2)answer=0;')
