"""Lower long rules to 64-site pages. No per-width register arrays."""
def lower(e,M):
    M.edit(e,'domain.h','            v[0]+=t;','            v[0]+=t;v[1+j/64]+=t;')
    d=e/'domain.metal'
    s=d.read_text()
    def sub(a,b):
        nonlocal s
        M.need(a in s,'stream '+a)
        s=s.replace(a,b)
    sub('#define SW ((EMITTER_COUNT+31)/32)','#define SW 2\n#define TOTAL (EMITTER_COUNT/32)')
    sub('float4 inv;bool valid;','float4 inv;bool valid;uint offset;')
    sub('row*SW+k','row*TOTAL+k')
    if 'depthCut(' in s:
        sub('float(32*j)','float(bank.offset+32*j)')
        sub('float(32*j+32)','float(bank.offset+32*j+32)')
        sub('uint(i))*SW+j','uint(i))*TOTAL+j')
    sub('liveCount(u.dark)==EMITTER_COUNT','liveCount(u.dark)==64')
    sub('costExact(SourceCap a,LiveSet b)','costExact(SourceCap a,LiveSet b,uint offset)')
    sub('costExact(a,open)','costExact(a,open,bank.offset)')
    sub('direction(a,node(j))','direction(a,node(j+offset))')
    sub('bank.p+(4352+EMITTER_COUNT)*SW','bank.p-bank.offset/32+(4352+EMITTER_COUNT)*TOTAL')
    sub('n>EMITTER_COUNT/2','n>32')
    sub('n==EMITTER_COUNT&&subtract','n==64&&subtract')
    sub('selected(basis,b)','selected(basis+1025*(bank.offset/32),b)')
    sub('lobe(p,basis[0])','lobe(p,basis[1+bank.offset/64])')
    sub('width=EMITTER_COUNT/CORRECT','width=64/CORRECT')
    sub('float4 v=node(j);','float4 v=node(j+bank.offset);')
    sub('float3 t=emitterRule[j],w;','float3 t=emitterRule[j+bank.offset],w;')
    sub('    PositiveSupport u={absent(),allLive()};\n    if(shape==1)', '''    uint seed=sourceHash(g.positiveKey+light*0x9e3779b9u+SHIFT);
#if RESPONSE && CORRECT
    if(shape==1&&eligible(a)){
        // Full support has one global moment, independent of width.
        device const float4 *basis=reinterpret_cast<device const float4*>(bank.p+(4352+EMITTER_COUNT)*TOTAL);
        Lobe p=fit(a);float3 sum=lobe(p,basis[0])/float(EMITTER_COUNT);
        constexpr uint width=EMITTER_COUNT/CORRECT;
        for(uint k=0;k<CORRECT;k++){
            uint j=k*width+(sourceHash(seed+k*2654435761u)&(width-1));
            float4 v=node(j);
            sum+=(sourceBRDF(a,direction(a,v))-lobe(p,v))/float(CORRECT);
        }
        return sum;
    }
#endif
    float3 result=0;
    #pragma clang loop unroll(disable)
    for(uint offset=0;offset<EMITTER_COUNT;offset+=64){
    bank.offset=offset;
    PositiveSupport u={absent(),allLive()};
    if(shape==1)''')
    sub('    return price(a,bank,open,sourceHash(g.positiveKey+light*0x9e3779b9u+SHIFT));','''    result+=price(a,bank,open,seed+offset*2654435761u);
    bank.p+=SW;
    }
    return result;''')
    d.write_text(s)

def tensor_pages(e,M,tolerance):
    import payable_quad
    # Install coefficients after generation of the bounded-width loop.
    # Replace the old per-page valuation completely. Accumulate moments
    # across all pages before applying the coefficient vector once.
    payable_quad.lower(e,M,tolerance)
    path=e/'domain.metal';s=path.read_text()
    i=s.index('inline float3 price(');j=s.index('inline float3 domainResponse(',i)
    s=s[:i]+s[j:]
    i=s.index('#if RESPONSE && CORRECT');j=s.index('    float3 result=0;',i)
    s=s[:i]+'''    device const float4 *basis=reinterpret_cast<device const float4*>(bank.p+(4352+EMITTER_COUNT)*TOTAL);
    device const float4 *second=basis+257+1025*TOTAL;
    Lobe p={};
    if(eligible(a))p=fit(a);
    constexpr uint width=EMITTER_COUNT/CORRECT;
    if(shape==1&&p.valid){
        float3 sum=(linearTerms(p,basis[0])+tensorTerm(p,second[0]))/float(EMITTER_COUNT);
        for(uint k=0;k<CORRECT;k++){
            uint j=k*width+(sourceHash(seed+k*2654435761u)&(width-1));
            float4 v=node(j);
            sum+=(sourceBRDF(a,direction(a,v))-lobe(p,v))/float(CORRECT);
        }
        return sum;
    }
    float4 mass=0,other=0;
'''+s[j:]
    s=s.replace('    result+=price(a,bank,open,seed+offset*2654435761u);','''    uint n=liveCount(open),page=offset/64;
    if(n>16&&p.valid){
        bool sub=n>32;
        LiveSet b=open;
        if(sub)for(uint j=0;j<2;j++)b.w[j]=~b.w[j];
        float4 l=selected(basis+2050*page,b),r=selected(second+2050*page,b);
        mass+=sub?basis[1+page]-l:l;
        other+=sub?second[1+page]-r:r;
        for(uint k=offset/width;k<=(offset+63)/width;k++){
            uint j=k*width+(sourceHash(seed+k*2654435761u)&(width-1));
            if(j>=offset&&j<offset+64&&(open.w[(j-offset)/32]&(1u<<(j&31)))){
                float4 v=node(j);
                result+=(sourceBRDF(a,direction(a,v))-lobe(p,v))/float(CORRECT);
            }
        }
    }else if(n)result+=costExact(a,open,offset);''')
    s=s.replace('    return result;\n}', '    return result+(linearTerms(p,mass)+tensorTerm(p,other))/float(EMITTER_COUNT);\n}')
    M.need('result+(linearTerms' in s and 'result+=price(' not in s,'tensor pages')
    path.write_text(s)
