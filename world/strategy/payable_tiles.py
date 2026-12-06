"""Move cone discovery out of the reader. Reuse the same translated tile lists."""
def extend(e,M,n):
    def edit(x,y):M.edit(e,'domain_tile.metal',x,y)
    M.edit(e,'domain.h','32+192*lights',f'32+{32+n*16}*lights')
    edit('uint4 edge[10]','uint4 edge[%d]'%n)
    edit('if(count==10)','if(count==%d)'%n)
    # Complete count starts at 256 to keep 11/12/13 sentinel meanings.
    # Unfinished enlarged cells retain only the validated history prefix.
    edit('cell.n=count+(incomplete?16:0);','cell.n=incomplete?13:256+count;')
    edit('bool incomplete=n>=16;n&=15;','bool incomplete=false;if(n>=256)n-=256;')
    edit('if(++visited>640)','if(++visited>2048)')
def shared(e,M):
    import reach_compile
    reach_compile.patch(e,'sd')
    # A contour is only a compression of an internal subtree. Use its
    # unmerged children for the paired mask variant.
    M.edit(e,'domain_tile.metal','            uint state=outlineCell','            ++i;continue;uint state=outlineCell')
    M.edit(e,'domain_tile.metal','if(n>=256)n-=256;','if(n>=256){n-=256;if(n)return 0;}')

def compact(e,M):
    # Keep four complete seed keys for spill. The ordinary-success list
    # only consumes one pointer. Group identity is already in the face.
    M.edit(e,'world.mm','beams.domain.contours=(sourceMethod>=30&&sourceMethod<=36)||sourceMethod==42||sourceMethod>=44;', 'beams.domain.contours=false;')
    M.edit(e,'domain_tile.metal','uint4 edge[62];','uint4 edge[4];uint refs[62];')
    M.edit(e,'domain_tile.metal','cell.edge[count++]=uint4(ptr,group,k,0);','cell.refs[count++]=ptr;')
    M.edit(e,'domain.h','32+1024*lights','32+352*lights')
    M.edit(e,'domain.metal','        else key=cell.edge[i];','        else{uint ptr=cell.refs[i];key=uint4(ptr,as_type<uint>(p[ptr+1].w),1,0);}')
    # No neighbourhood proposal consumes the former N by N rows.
    f=e/'domain.h';s=f.read_text()
    i=s.index('        // Which surviving rays');j=s.index('        data[0].y=word',i)
    f.write_text((s[:i]+s[j:]).replace('(17*4*64+N)*W','17*4*64*W'))
    f=e/'domain.metal';s=f.read_text()
    f.write_text(s.replace('(4352+EMITTER_COUNT)*','4352*'))

def cap(e,M,here):
    # Post-hoc work policy. A generic face may cost one pair of threshold
    # rows per edge plus two depth tests. Reject construction once possible
    # row pairs exceed one eighth of nominal sites. No scene labels.
    M.edit(e,'domain_tile.metal','    cell.n=11;\n    bool incomplete=false;', '    cell.n=11;\n    uint effort=0; bool incomplete=false;')
    M.edit(e,'domain_tile.metal','                if(count==62){','''                effort+=(k==1?as_type<uint>(p[ptr].w)+2:1);
                if(count==62||effort*8>EMITTER_COUNT){''')
    legacy=(here/'survivor.metal').read_text()
    M.edit(e,'domain.metal','inline float3 domainResponse(',legacy[legacy.index('inline uint chooseSite('):]+'\ninline float3 domainResponse(')
    M.edit(e,'domain.metal','    if(shape==3)return 0;', '''    if(!shape&&g.primaryClear&&g.domainId&&!a.inside){
        device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);
        uint base=as_type<uint>(b[0].x);
        device const DomainCell &cell=reinterpret_cast<device const DomainCell*>(b+base+2*tiles)[light*tiles+g.domainId-1];
        if(cell.n<256)return surviving(scene,g,a,radius,light,m);
    }
    if(shape==3)return 0;''')

def whole(e,M):
    # Prove the entire finite emitter at the actual receiver before
    # paging. An empty per-page uncertainty mask alone cannot do this.
    path=e/'domain_tile.metal';s=path.read_text()
    start=s.index('inline uint domainRead(')
    extra=s[start:].replace('domainRead(','wholeRead(').replace('if(n>=256){n-=256;if(n)return 0;}','if(n>=256)n-=256;')
    path.write_text(s+extra)
    M.edit(e,'domain.metal','    if(shape==3)return 0;','''    if(!a.inside&&!shape){
        DomainMask probe={};
        uint proof=wholeRead(g,light,a.origin,a.d-.0003f*a.N,radius,probe);
        if(proof==1||proof==3)shape=proof;
    }
    if(shape==3)return 0;''')

def polar64(e,M):
    # Same continuous whole-domain proof and six-term admission as A.
    # The comparison changes only the integral after those tests pass.
    import math,numpy as np
    x,w=np.polynomial.legendre.leggauss(4)
    nodes=[]
    for r,h in zip((x+1)/2,w/32):
        for j in range(16):
            phi=2*math.pi*j/16
            nodes.append((h,math.sqrt(r)*math.cos(phi),math.sqrt(r)*math.sin(phi),r))
    M.need(len(nodes)==64 and abs(sum(v[0] for v in nodes)-1)<1e-13,'whole rule')
    table=',\n'.join('float4('+','.join(f'{x:.10e}f' for x in v)+')' for v in nodes)
    path=e/'domain.metal';s=path.read_text()
    i=s.index('        float3 sum=(linearTerms(p,basis[0])')
    j=s.index('        return sum;',i)
    s=s[:i]+'''        float3 sum=0;
        #pragma clang loop unroll(disable)
        for(uint j=0;j<64;j++){
            float4 q=wholeRule[j];
            sum+=q.x*sourceBRDF(a,direction(a,q));
        }
'''+s[j:]
    path.write_text('constant float4 wholeRule[64]={'+table+'};\n'+s)
