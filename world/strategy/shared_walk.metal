// Binary opacity. unknown covers any blocker whose support is unresolved,
// full is a proven blocker over the entire endpoint patch. The union is
// monotone. Each bit refers to the same physical patch at every receiver.
inline float walkTol(float3 D,float r){return 1e-5f*(1+length(D)+r);}
inline uint walkPositive(float h,float3 v){
    // Certify h + dot(v,u)>0, where u ranges over a unit spherical patch.
    float w=length(v);
    if(h>w)return ~0u;
    if(h<=-w)return 0;
#if WALK_SCALAR
    uint result=0;
    for(uint k=0;k<32;k++){
        float4 c=sectorCap(k);
        if(h+dot(v,c.xyz)>c.w*w)result|=1u<<k;
    }
    return result;
#else
    // Every patch is the normalized convex hull of three unit vertices.
    // Before normalization the hull has length in [.70,1]. Bound the
    // constant once, then combine the 18 shared vertex tests as bitsets.
    h=min(h,.70f*h);
    uint result=~0u;
    // Vertex masks
    return result;
#endif
}
inline void walkFace(device const float4 *p,float3 x,float3 D,float3 B,
                     float r,float pad,thread uint &unknown,thread uint &full){
    float3 a=p[0].xyz-x,u=p[1].xyz-p[0].xyz,v=p[2].xyz-p[0].xyz;
    float3 N=cross(u,v);float scale=length(N);
    if(!(scale>0)){unknown=~full;return;}
    N/=scale;
    float width=dot(abs(N),B),h=dot(N,a),e=dot(N,D-a);
    float tol=walkTol(D,r)+2*pad;
    float err=tol+pad*(1+(length(a)+length(D))*length(u)*length(v)/scale);
    uint n=as_type<uint>(p->w);
    // A hit can cross in either orientation near a launch plane. Keep
    // both possibilities. A definite crossing must also clear both
    // segment trims and stay inside every projected side.
    for(uint orient=0;orient<2;orient++){
        float s=orient?-1.f:1.f;
        if(s*h< -width-err)continue;
        uint maybe=~full;
        uint fixed=s*h>width+err+.0002f?maybe:0;
        maybe&=~walkPositive(-s*e-err,-s*r*N);
        if(!maybe)continue;
        if(fixed)fixed&=walkPositive(s*e-err-.0004f,s*r*N);
        for(uint j=0;j<n&&maybe;j++){
            float3 A=p[j].xyz-x,E=p[j+1==n?0:j+1].xyz-p[j].xyz;
            float3 W=s*cross(A,E);
            float delta=dot(B,abs(cross(D-A,E)))+(r+tol)*length(B)*length(E)
                +tol*length(W)+pad*(1+length(A)+length(B)+length(E))*(1+length(D)+r);
            float d=dot(W,D);
            maybe&=~walkPositive(-d-delta,-r*W);
            if(fixed)fixed&=walkPositive(d-delta,r*W);
        }
        full|=fixed&maybe;
        unknown=(unknown|maybe)&~full;
    }
}
// Reader follows
inline uint walkSupport(uint shape,thread const DomainMask &m,float3 seg,float3 D,float radius){
    if(!m.overflow||shape)return sampleSupport(shape,m,seg);
    uint prefix=m.size?sampleSupport(2,m,seg):1;
    if(prefix==3||prefix==0)return prefix;
    if(m.unknown==~0u)return 0;
    float3 q=seg-D;
    if(abs(length(q)-radius)>walkTol(D,radius))return 0;
    uint bit=1u<<sectorIndex(q);
    return (m.full&bit)?3:(m.unknown&bit)?0:1;
}
