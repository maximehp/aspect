"""Condition each angular family separately. Merge overlapping shadows even without an edge match."""
import math
def lower(e,M,k,fit=True):
    overlap=k[0] in 'CDEFIK'
    full=fit and k[0] in 'DEIK'
    ring=k[0] in 'EIK'
    t='domain_tile.metal';d='domain.metal'
    def edit(x,y):M.edit(e,t,x,y)
    edit('    float4 moment[6];','    char event[SP_MAX];uint need[4][SP_N],overlap[SP_N];float4 moment[6];')
    edit('inline bool spGuard','inline int spGuard')
    edit('if(dot(n,g.xyz)<.995f)continue;', '''if(dot(n,g.xyz)<.995f||abs(t-g.w)>.00008f+.02f*dot(abs(g.xyz),B))continue;''')
    edit('c.guard[j].w=need;return true;','c.guard[j].w=need;return 1+j;')
    edit('c.state.y=j+1;return true;','c.state.y=j+1;return 1+j;')
    edit('bool cond=false;\n        if(abs(t)<=u&&abs(z)>r+eps){','int cond=0;\n        if(abs(t)<=u){')
    edit('cond=spGuard(c,n*s,t*s+margin,B);','cond=int(s)*spGuard(c,n*s,t*s+margin,B);')
    edit('c.state.z+=uint(cond);','c.state.z+=uint(cond!=0);c.event[c.state.w]=char(cond);')
    edit('struct SpResult {bool', 'struct SpResult {uint need;bool overlap;float4 moment;float3 axis;bool')
    edit('thread SpResult &s){','thread SpResult &s,int event){')
    edit('s.possible=true;if(!guard)s.conditional=true;', '''s.possible=true;
    if(event&&((event>0?b:-b)>w))s.need|=1u<<(abs(event)-1);
    else s.conditional=true;''')
    edit('ep[l],pad,z[l]);','ep[l],pad,z[l],int(c.event[i]));')
    edit('            uint dark=simd_or','''            for(uint g=0;g<4;g++){
                uint mask=simd_or((s.need&(1u<<g))?bit:0);
                if(!lane)c.need[g][i]=mask;
            }
            uint mixed=simd_or(s.overlap?bit:0);if(!lane)c.overlap[i]=mixed;
            uint dark=simd_or''')
    if overlap:
        edit('    bool inside=fwd||rev;', '    float4 moment=0;float3 axis=0;bool inside=fwd||rev;')
        edit('weak++;key=', '''weak++;
            float scale=(rev?-1.f:1.f)/max(1e-20f,len);
            axis=e*scale;
            moment=float4(q*scale,abs(scale)*eps*(length(q)+(length(A)+len+length(B))*(length(E)+h+length(B))));
            key=''')
        edit('        s.edge=key;', '''        if(s.edge&&!s.blocked){
            float4 m=s.moment+moment;float3 v=s.axis+axis;
            float bound=dot(B,abs(cross(E,v)-m.xyz))+h*(length(m.xyz)+length(B)*length(v))+m.w;
            if(dot(m.xyz,E)>bound){s.blocked=true;s.overlap=true;}
        }
        s.edge=key;s.moment=moment;s.axis=axis;''')
    # Never use an aggregate fit for a different set. A failed guard can
    # free additional directions, but they still get exact material here.
    M.edit(e,d,'        // SP_CHECK','''        uint fittedSet=clear;
        if(!ok){
            clear=c.openIf[k%SP_N];
            for(uint g1=0;g1<c.state.y;g1++){
                float4 g2=c.guard[g1];
                if(dot(delta,g2.xyz)<=g2.w)clear&=~c.need[g1][k%SP_N];
            }
        }
        // SP_CHECK''')
    M.edit(e,d,'if(!fitted)for(uint bits=clear;','for(uint bits=clear&~(fitted?fittedSet:0u);')
    if full:clear(e,M,k,ring)

def clear(e,M,k,ring):
    # The ordinary compiler's complete clear proof also pays for the
    # spatially varying full moment. Emit immutable coefficients.
    n=int(k[1:]);m=[0.]*10
    for j in range(n):
        x=(j+.5)/n;a=2*math.pi*(j+.5)*.6180339887498948482
        u,v=math.sqrt(x)*math.cos(a),math.sqrt(x)*math.sin(a)
        for i,z in enumerate([1,u,v,x,u*u-v*v,2*u*v,u*x,v*x,u*x*x,v*x*x]):m[i]+=z
    if ring:m=[n,0,0,n/2,0,0,0,0,0,0]
    def vec(z):return 'float4('+','.join(f'{x:.10e}f' for x in z)+')'
    mark='    if(shape==3)return 0;'
    M.edit(e,'domain.metal',mark,mark+'''
    if(g.primaryClear&&shape==1&&a.nv>.06f&&dot(a.N,a.d)>radius&&
       sign(dot(a.plane,a.V))*dot(a.plane,a.d)>radius*length(a.plane)&&
       a.cap<.14f*a.aa*max(.06f,1+dot(a.V,a.k))){
        Lobe v=fit(a);
        if(v.valid){
            // SP_FULL
            float4 m='''+vec(m[:4])+''',q='''+vec(m[4:6]+[0,0])+''',r='''+vec(m[6:])+''';
            float h=a.cap;
            float2 t=sqrt(2*h)*(m.yz*(1-sqrt(1-.5f*h))-.25f*h*r.xy-(h*h/32)*r.zw);
            return (linearTerms(v,m)+tensorTerm(v,q)+v.c*(dot(a.N,t.x*a.X+t.y*a.Y)/dot(a.N,a.k)))/EMITTER_COUNT;
        }
    }''')
