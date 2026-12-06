"""Audit distinct originating draw representatives across merged guards and summed predicates."""
def lower(e,M,inc):
    h='domain.h';t='domain_tile.metal';d='domain.metal'
    def sh(x,y):M.edit(e,t,x,y)
    M.edit(e,h,'        unsigned nextSide=1;', '''        std::vector<unsigned> owner(links.size(),~0u);
        for(unsigned bi=0;bi<b.size();bi++)if(b[bi].rayVisible())
            for(int j=0;j<b[bi].count;j+=3)owner[(b[bi].first+j)/3]=bi;
        unsigned nextSide=1;''')
    M.edit(e,h,'                data[addr].w=word(f.v.size());',
           '                data[addr+2].w=word(owner[f.head]);data[addr].w=word(f.v.size());')
    sh('    char event[SP_MAX];','    uint4 authors;uint shared;uint mixedDraw[SP_N];char event[SP_MAX];')
    sh('    c.state=0;','    c.state=0;c.authors=~0u;c.shared=0;')
    sh('        c.state.z+=uint(cond!=0);','''        if(cond){
            uint j=abs(cond)-1,id=as_type<uint>(v[2].w);
            if(c.authors[j]!=~0u&&c.authors[j]!=id)c.shared|=1u<<j;
            c.authors[j]=id;
        }
        c.state.z+=uint(cond!=0);''')
    sh('struct SpResult {uint need;', 'struct SpResult {uint owner;bool mixedDraw;uint need;')
    sh('        s.edge=key;s.moment=moment;', '''        uint owner=as_type<uint>(v[2].w);
        if(s.blocked&&s.edge&&s.owner!=owner)s.mixedDraw=true;
        s.owner=owner;s.edge=key;s.moment=moment;''')
    sh('            uint mixed=simd_or','''            uint diff=simd_or(s.mixedDraw?bit:0);if(!lane)c.mixedDraw[i]=diff;
            uint mixed=simd_or''')
    import re
    src=(e/t).read_text();n=int(re.search(r'#define SP_N (\d+)',src)[1])
    old=int(re.search(r'sizeof\(DomainCell\)==(\d+)',src)[1])
    new=old+16+((4+4*n+15)//16)*16
    sh('sizeof(DomainCell)=='+str(old),'sizeof(DomainCell)=='+str(new))
    M.edit(e,h,'32+'+str(old)+'*lights','32+'+str(new)+'*lights')
    mark='        uint fittedSet=clear;'
    M.edit(e,d,mark,inc('drawPair','popcount(c.mixedDraw[k%SP_N])')+
           'if(ok&&c.shared){'+inc('mixedGuard','popcount(clear)')+'}'+mark)
