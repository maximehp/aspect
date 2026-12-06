"""Use incomplete blocked unions only as predictors. Correct both signs."""
from moment import edit,here
def retain(e):
    # A failed ten-entry tile still contains ten potential blocker records.
    # Treat them as a one-sided union. Never certify the complement.
    f='domain_tile.metal'
    edit(e,f,'    if(n==11||n==13)return 0;', '''
    bool suffix=n==13;
    if(suffix)n=10;
    if(n==11||n==13)return 0;''')
    edit(e,f,'    bool failed=incomplete;','    bool failed=incomplete||suffix;')
def residual(e,predict=True):
    f='domain.metal'
    s=(here/'moment_arc.metal').read_text()
    i=s.index('        float u=fract(');j=s.index('template<bool Fast,bool Verify>\ninline float3 arcResponse')
    s=s[:i]+'''
        // Integrate the linear surrogate on exactly the intervals that
        // the conditional positive sampler calls open. Their complement
        // includes all supposedly dark support.
        if(mass>0){
            float3 w;
            bandDraw(a,z,s,uv.y,cut,n,opened,mass,w);
            const float3 v=t*w-.0003f*a.N;
            if(bandClear(scene,a.origin,v))correction+=mass*sourceBRDF(a,w);
            if(Verify){
                float3 integral=s*.5f*invPi*(xy.x*a.X+xy.y*a.Y)+z*mass*a.k;
                correction+=slope*dot(a.N,integral-mass*w);
            }
        }
        uint draw=sourceHash(seed^sourceHash(j+0xa569123fu));
        float complement=0,prev=0;
        for(uint i=0;i<=n;i++){
            if(!(opened&(1u<<i)))complement+=cut[i]-prev;
            prev=cut[i];
        }
        if(complement>0&&(draw&7u)==0){
            float3 w;
            float u=float(draw>>8)*0x1p-24f;
            bandDraw(a,z,s,u,cut,n,~opened,complement,w);
            if(bandClear(scene,a.origin,t*w-.0003f*a.N))correction+=8*complement*sourceBRDF(a,w);
        }
    }
    return correction/float(count);
}
'''+s[j:]
    s=s.replace('    float4 moment=0;', '''    uint seed=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^sourceHash(as_type<uint>(a.origin.z)));
    float3 slope=Verify?sourceBRDF(a,a.k)/max(1e-6f,dot(a.N,a.k)):float3(0);''')
    s=s.replace('float q=(j+.5f)/float(count)*a.cap;','float2 uv=sourceSite(j,count,seed);float q=uv.x*a.cap;')
    s=s.replace('2e-6f*(t+.0003f)','0.f')
    # No band gap needed. A zero-width band must not leave duplicate
    # endpoints in different states, so use the same sign bit twice.
    s=s.replace('for(uint k=0;k<2;k++){','for(uint k=0;k<1;k++){').replace('1u<<(i+4*k)','17u<<i')
    s=s.replace('arcEligible','resEligible').replace('ArcAxis','ResAxis').replace('arcAxis','resAxis').replace('integrateArc','integrateResidual').replace('arcResponse','resResponse')
    s=s.replace('    if(Fast&&m.size<=2)','    if(m.size<=2)')
    # Only incomplete masks enter this experiment.
    s=s.replace('shape==2&&!a.inside','shape==0&&!a.inside')
    edit(e,f,'inline float3 domainResponse(',s+'\ninline float3 domainResponse(')
    mark='    // Instrumentation hook.'
    edit(e,f,mark,mark+'\n    if(m.size&&resEligible(a,radius,shape))return resResponse<false,'+('true' if predict else 'false')+'>(scene,a,m,EMITTER_COUNT);')

def projected(e):
    # Sample the integrated projected measure rather than adding noisy
    # signed differences when a predicted opening turns out to be dark.
    f='domain.metal';text=(e/f).read_text()
    a=text.index('            const float3 v=t*w-.0003f*a.N;')
    b=text.index('        uint draw=sourceHash',a)
    edit(e,f,text[a:b],'''            float norm=mass;
            if(Verify){
                float3 integral=s*.5f*invPi*(xy.x*a.X+xy.y*a.Y)+z*mass*a.k;
                float flux=dot(a.N,integral),cosine=dot(a.N,w);
                float nd=dot(a.N,a.k);
                float ceiling=z*nd+s*sqrt(max(0.f,1-nd*nd));
                uint trial=sourceHash(seed+0xe381f32du+j);
                if(flux>0&&cosine>0&&float(trial>>8)*0x1p-24f*ceiling<cosine)
                    norm=flux/cosine;
                else{
                    float fresh=float(sourceHash(seed+0xa13e1295u+j)>>8)*0x1p-24f;
                    bandDraw(a,z,s,fresh,cut,n,opened,mass,w);
                }
            }
            if(bandClear(scene,a.origin,t*w-.0003f*a.N))correction+=norm*sourceBRDF(a,w);
        }
''')
