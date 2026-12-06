"""Resolve the anisotropic quadratic response and screen at held-out angles."""
import math

def lower(e,M,tolerance):
    # Second tensor shares the material-independent lookup coordinates.
    M.edit(e,'domain.h','        data.insert(data.end(),v.begin(),v.end());','''        data.insert(data.end(),v.begin(),v.end());
        std::fill(v.begin(),v.end(),float4{});
        for(unsigned j=0;j<N;j++){
            float4 t={float(x[j]*x[j]-y[j]*y[j]),float(2*x[j]*y[j]),0,0};
            v[0]+=t;v[1+j/64]+=t;
            unsigned k=257+1025*(j/32)+256*((j%32)/8);
            for(unsigned i=0;i<256;i++)if(i&(1u<<(j%8)))v[k+i]+=t;
        }
        data.insert(data.end(),v.begin(),v.end());''')
    def v(i,r):
        a=math.pi*i/4
        return f'float4(1,{r*math.cos(a):.10e}f,{r*math.sin(a):.10e}f,{r*r:.10e}f)'
    nodes=','.join(v(i,math.sqrt(2/3)) for i in range(8))
    test=','.join(v(i+.5,1) for i in range(0,8,2))
    p=e/'domain.metal';s=p.read_text()
    i=s.index('struct Lobe');j=s.index('inline float4 selected',i)
    s=s[:i]+f'''
constant float4 ringFit[8]={{{nodes}}};
constant float4 rimTest[4]={{{test}}};
#define CHECK_TOL {tolerance:.8e}f
'''+'''struct Lobe {float3 c,x,y,z,s,t;bool valid;};
inline float3 tensorTerm(Lobe p,float4 m){return p.s*m.x+p.t*m.y;}
inline float3 linearTerms(Lobe p,float4 v){return v.x*p.c+v.y*p.x+v.z*p.y+v.w*p.z;}
inline float3 lobe(Lobe p,float4 v){
    return linearTerms(p,v)+p.s*(v.y*v.y-v.z*v.z)+p.t*(2*v.y*v.z);
}
inline Lobe fit(SourceCap a){
    Lobe p={};p.c=sourceBRDF(a,a.k);
    float3 peak=p.c;
    for(uint j=0;j<8;j++){
        float4 v=ringFit[j];float3 f=sourceBRDF(a,direction(a,v));
        peak=max(peak,f);
        p.x+=v.y*f;p.y+=v.z*f;p.z+=f;
        p.s+=(v.y*v.y-v.z*v.z)*f;p.t+=2*v.y*v.z*f;
    }
    p.x*=.375f;p.y*=.375f;p.z=(p.z*.125f-p.c)*1.5f;
    p.s*=.5625f;p.t*=.5625f;
    float3 err=0;
    for(uint j=0;j<4;j++){
        float4 v=rimTest[j];float3 f=sourceBRDF(a,direction(a,v));
        peak=max(peak,f);err=max(err,abs(f-lobe(p,v)));
    }
    p.valid=all(err<=CHECK_TOL*peak+1e-6f);
    return p;
}
'''+s[j:]
    s=s.replace('    bool subtract=', '''    if(!p.valid)return costExact(a,open);
    device const float4 *second=basis+257+1025*SW;
    bool subtract=''')
    s=s.replace('float3 sum=subtract?lobe(p,basis[0])-lobe(p,mass):lobe(p,mass);',
                '''float4 extra=(n==EMITTER_COUNT&&subtract)?float4(0):selected(second,b);
    float3 sum=subtract?linearTerms(p,basis[0]-mass)+tensorTerm(p,second[0]-extra):
                        linearTerms(p,mass)+tensorTerm(p,extra);''')
    p.write_text(s)
