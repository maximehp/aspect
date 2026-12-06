"""Conditioned point and material controls on the same sampled launches."""
from pathlib import Path
def add(e,inc):
    d=e/'domain.metal';s=d.read_text()
    helper=(Path(__file__).parent/'spatialopt_probe.metal').read_text().replace('sourceBRDF(','spOracle(')
    x=(e/'source.metal').read_text();x=x[x.index('inline float3 sourceBRDF('):x.index('inline float3 sourceSegment(')]
    import re
    x=re.sub(r'atomic_fetch_add_explicit\([^;]+;','',x).replace('sourceBRDF(','spOracle(')
    if 'uint fittedSet=' in s:helper=helper.replace('pad,s);','pad,s,int(c.event[i]));').replace('if(ok&&(f>>31))continue;','')
    helper='#define SP_COUNT (SP_N*32)\n'+x+helper
    s=s.replace('inline void spApply(',helper+'\ninline void spApply(')
    s=s.replace('uint nLit=0,nKnown=0;', 'float3 discrete=0,dense=0,approx=sum;uint nLit=0,nKnown=0;')
    mark='            if(lit){nLit++;nKnown+=uint(use);}'
    s=s.replace(mark,mark+'''
            if(probe&&lit&&!use){
                if(spRestrict(b,c,a,r,j,seg,ok,true)){'''+inc('extraFixed')+'''}
                if(spRestrict(b,c,a,r,j,seg,ok,false)){'''+inc('extraLocal')+'''}
            }
            if(probe&&fitted&&use){float3 v=spOracle(a,w);discrete+=v;dense+=spDense(a,j,v);}
''')
    extra='if(fitted){'+inc('fitSample')
    for name,u,v in [('fitNom','approx','discrete'),('fitDense','approx','dense'),('nomDense','discrete','dense')]:
        extra+='''{float h=length('''+u+'-'+v+')/max(1e-6f,length('+v+'));'+inc(name+'E2','uint(1e9f*min(.01f,h*h)+.5f)')+'if(h>.1f){'+inc(name+'Large')+'}}'
    extra+='}'
    s=s.replace('    if(probe){atomic_','    if(probe){'+extra+'atomic_')
    if 'uint fittedSet=' in s:s=s.replace('probe&&fitted&&use','probe&&fitted&&((fittedSet>>(j&31))&1u)')
    d.write_text(s)

def fine(e,inc):
    """Nested accuracy diagnostic in radius rather than area coordinates.

    Compare two independent Gauss product orders on each declared positive
    sector. This checks the integrated material, conditional on the sign.
    """
    from numpy.polynomial.legendre import leggauss
    d=e/'domain.metal';s=d.read_text()
    if '#define SP_COUNT' not in s:raise ValueError('expected spatial probe')
    helpers=''
    for n in (6,12):
        x,w=leggauss(n)
        values=','.join(f'float2({u:.11e}f,{v:.11e}f)' for u,v in zip(x,w))
        helpers+=f'constant float2 spQuad{n}[{n}]={{{values}}};\n'
        helpers+='''inline float3 spGaussN(SourceCap a,uint j){
    float3 cell=spRing(j%SP_COUNT);
#if SP_COUNT<EMITTER_COUNT
    float3 t=spParent(j%SP_COUNT);
#else
    float3 t=emitterRule[j];
#endif
    float angle=atan2(t.z,t.y),lo=sqrt(cell.x),hi=sqrt(cell.y);
    float3 result=0;
    #pragma clang loop unroll(disable)
    for(uint i=0;i<N;i++){
        float2 x=spQuadN[i];float r=mix(lo,hi,.5f*(x.x+1));
        float3 inner=0;
        #pragma clang loop unroll(disable)
        for(uint k=0;k<N;k++){
            float2 y=spQuadN[k];float phi=angle+cell.z*y.x;
            float4 q=float4(1,r*float2(cos(phi),sin(phi)),r*r);
            inner+=y.y*spOracle(a,direction(a,q));
        }
        result+=(r*x.y)*inner;
    }
    return result*(.5f/(hi+lo));
}
'''.replace('GaussN','Gauss'+str(n)).replace('QuadN','Quad'+str(n)).replace('<N;','<'+str(n)+';')
    s=s.replace('inline void spApply(',helpers+'\ninline void spApply(')
    s=s.replace('float3 discrete=0,dense=0,approx=sum;', 'float3 discrete=0,dense=0,approx=sum,q6=0,q12=0;')
    s=s.replace('dense+=spDense(a,j,v);','''dense+=spDense(a,j,v);
        if(j<SP_COUNT){
            q6+=(EMITTER_COUNT/SP_COUNT)*spGauss6(a,j);
            q12+=(EMITTER_COUNT/SP_COUNT)*spGauss12(a,j);
        }''')
    extra=''
    for name,term in [('quad6','q6'),('centre','discrete'),('compiled','approx')]:
        extra+='''{float error=length('''+term+'''-q12)/max(1e-6f,length(q12));'''+inc(name+'E2','uint(1e11f*min(9e-6f,error*error)+.5f)')+'if(error>.003f){'+inc(name+'Clip')+'}}'
    d.write_text(s.replace('    if(probe){if(fitted){','    if(probe){if(fitted){'+extra))
