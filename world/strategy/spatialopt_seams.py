"""Attach provenance to the exact cancelled edge. Audit builds only."""
def install(e,M):
    p=e/'domain.h'
    if 'unsigned nextSide=' not in p.read_text():return False
    def edit(x,y):M.edit(e,'domain.h',x,y)
    edit('            for(auto bi:entry.second){','''            struct Mark {unsigned first=~0u,raw=0,final=0;bool seam=false,hinge=false;float3 n={};};
            std::map<std::pair<unsigned,unsigned>,Mark> marks;
            for(auto bi:entry.second){''')
    edit('                    faces.push_back(std::move(f));','''                    for(unsigned i=0;i<3;i++){
                        auto &m=marks[std::minmax(f.v[i],f.v[(i+1)%3])];
                        if(!m.raw)m.first=bi;else m.seam|=m.first!=bi;
                        m.raw++;
                    }
                    faces.push_back(std::move(f));''')
    edit('            std::map<std::pair<unsigned,unsigned>,unsigned> side;', '''            for(auto &f:faces){
                float3 n=normalize(cross(p[f.v[1]]-p[f.v[0]],p[f.v[2]]-p[f.v[0]]));
                for(unsigned i=0;i<f.v.size();i++){
                    auto &m=marks[std::minmax(f.v[i],f.v[(i+1)%f.v.size()])];
                    if(!m.final)m.n=n;else m.hinge|=fabs(dot(m.n,n))<.99999f;
                    m.final++;
                }
            }
            std::map<std::pair<unsigned,unsigned>,unsigned> side;''')
    edit('                    unsigned key=id.first->second*2+(a>b);','''                    auto &m=marks[std::minmax(a,b)];
                    check(id.first->second<0x10000000u,@"diagnostic edge range");
                    unsigned key=id.first->second*8+4*(m.final==2&&m.hinge)
                        +2*(m.final==2&&m.raw==2&&m.seam)+(a>b);''')
    def shader(x,y):M.edit(e,'domain_tile.metal',x,y)
    # Reuse two otherwise identical totals by adding diagnostic mask rows.
    shader('float4 moment[6];','    uint bent[SP_N],seam[SP_N];float4 moment[6];')
    shader('    if(!lane){c.clear[i]', '''    uint bent=simd_or((s.joined&&(s.edge&4u))?bit:0);
            uint seam=simd_or((s.joined&&(s.edge&2u))?bit:0);
            if(!lane){c.bent[i]=bent;c.seam[i]=seam;c.clear[i]''')
    import re
    path=e/'domain_tile.metal';t=path.read_text()
    n=int(re.search(r'#define SP_N (\d+)',t)[1])
    old=int(re.search(r'sizeof\(DomainCell\)==(\d+)',t)[1])
    new=old+((8*n+15)//16)*16
    shader('sizeof(DomainCell)=='+str(old),'sizeof(DomainCell)=='+str(new))
    edit('32+'+str(old)+'*lights','32+'+str(new)+'*lights')
    return True
