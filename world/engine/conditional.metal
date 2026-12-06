// Signed receiver return on a random cosine slice. See SIGNED_RETURN.md.
// The two pilot hits only define a piecewise approximation. Even hidden,
// overlapping or wrongly ordered supports are corrected by tracing each
// nonempty stratum over its entire angular width.
inline uint rrBits(uint x){
    // MurmurHash3 fmix32 (Austin Appleby, public domain).
    x^=x>>16;x*=0x85ebca6bu;x^=x>>13;x*=0xc2b2ae35u;return x^(x>>16);
}
inline float rrU(uint k,uint j){
    return (float(rrBits(k+0x9e3779b9u*j)>>9)+.5f)*0x1p-23f;
}
inline float2 rrPair(uint k,uint j){return float2(rrU(k,j),rrU(k,j+1));}
inline float rrUpper(float3 o,float3 k,float3 t,Landing h,BeamReader b){
    // Pilot k-t lies in the angular triangle. Find its inward limit toward
    // k+t on this meridian, in slope coordinates before atan. Roundoff here
    // only moves a partition. Integration and sampling use the same endpoints.
    float3 d=h.cutOffset-o;
    float3 a=d+float3(b.v[b.ix[h.cutFirst]].p);
    float3 c=d+float3(b.v[b.ix[h.cutFirst+1]].p);
    float3 e=d+float3(b.v[b.ix[h.cutFirst+2]].p);
    float3x3 edges(cross(a,c),cross(c,e),cross(e,a));
    float3 A=k*edges,B=t*edges;
    bool3 closes=((A-B)>0)!=(B>0);
    float3 lim=select(float3(1e12f),-A/select(B,float3(1),B==0),closes&(B!=0));
    return atan(max(-1.f,min(lim.x,min(lim.y,lim.z))));
}
inline float rrMass(float lo,float hi){
    // Integral of 2 cos^2(theta)/pi over the stratum.
    return ((hi-lo)+cos(hi+lo)*sin(hi-lo))*0.3183098861837907f;
}
#if RETURN_CONTROL >= 7
// The receiver normal can look straight through the opening. Seek opposed
// edge planes on two transverse pairs instead of relying on a central hit.
// Extrapolate the pair through all slices. Endpoints outside a triangle,
// foreground overlap and coincident material seams are handled by residuals.
inline float3x3 rrPlanes(float3 o,float3 w,Landing h,BeamReader b){
    float3 d=h.cutOffset-o;
    float3 a=d+float3(b.v[b.ix[h.cutFirst]].p);
    float3 c=d+float3(b.v[b.ix[h.cutFirst+1]].p);
    float3 e=d+float3(b.v[b.ix[h.cutFirst+2]].p);
    float3x3 E(cross(a,c),cross(c,e),cross(e,a));
    for(int i=0;i<3;i++){
        float3 u=E[i];
        E[i]=u*copysign(rsqrt(max(dot(u,u),1e-28f)),dot(u,w));
    }
    return E;
}
#if RETURN_CONTROL == 9
// An internal seam can mask the actual aperture. Step just beyond the
// first projected edge toward the opposite pilot once. If another triangle
// covers that direction, consider its planes instead. This extrapolation
// may cross a real opening. Residual sampling still covers every direction.
inline float3x3 rrContinue(float3 o,float3 n,float3 axis,float3x3 E,
                          constant Frame &a,instance_acceleration_structure scene,BeamReader b){
    float3 A=n*E,B=axis*E;
    float3 u=select(float3(2),-A/select(B,float3(1),B==0),B<0);
    float end=min(u.x,min(u.y,u.z));
    if(abs(end)>.05f)return E;
    float3 w=normalize(n+(end+max(5e-6f,.004f*abs(end)))*axis);
    Landing next=land(scene,o,w,b.v,b.ix,b.starts,b.b,a);
    if(next.hit)return rrPlanes(o,w,next,b);
    return E;
}
#endif
inline bool rrGuide(float3 o,float3 n,float3 g,thread float3 &t,thread float3 &v,
                    constant Frame &a,instance_acceleration_structure scene,BeamReader b,
                    thread float3 &left,thread float3 &right){
    for(int j=0;j<2;j++){
        float3 h=j?v:t;
        float3 u=normalize(n-.35f*h),w=normalize(n+.35f*h);
        if(dot(g,u)<=0||dot(g,w)<=0)continue;
        Landing l=land(scene,o,u,b.v,b.ix,b.starts,b.b,a);
        if(!l.hit)continue;
        Landing r=land(scene,o,w,b.v,b.ix,b.starts,b.b,a);
        if(!r.hit)continue;
        float3x3 L=rrPlanes(o,u,l,b),R=rrPlanes(o,w,r,b);
#if RETURN_CONTROL == 9
        L=rrContinue(o,n,h,L,a,scene,b);
        R=rrContinue(o,n,-h,R,a,scene,b);
#endif
        float best=.98f;
        for(int i=0;i<3;i++){
            float x=dot(n,L[i]);
            if(abs(x)>.25f)continue;
            for(int m=0;m<3;m++){
                float y=dot(n,R[m]),width=-x-y;
                float score=-dot(L[i],R[m]);
                // A shared internal edge on one sheet suggests zero gap.
                // Prefer nearly opposed planes with a finite predicted gap.
                if(score>best&&width>2e-6f&&width<.08f&&abs(y)<.25f){
                    left=L[i];right=R[m];best=score;
                }
            }
        }
        if(best>.98f){
            float3 d=right-left;
            t=normalize(d-dot(d,n)*n);
            v=cross(n,t);
            return true;
        }
    }
    return false;
}
#endif
inline float4 conditionalReturn(float3 p,float3 n,float3 g,constant Frame &a,
    depth2d_array<float> z,instance_acceleration_structure scene,BeamReader b){
    const float halfPi=1.5707963267948966f;
    const float4 sky=float4(0,0,0,1);
    uint3 cell=as_type<uint3>(p);
    uint key=rrBits(RETURN_SEED^rrBits(cell.x)^rrBits(cell.y+17u)^rrBits(cell.z+41u));
    float4 sum=0;
#if RETURN_CONTROL != 1
    float signZ=copysign(1.f,n.z),f=-1/(signZ+n.z),xy=n.x*n.y*f;
    float3 t=float3(1+signZ*n.x*n.x*f,signZ*xy,-signZ*n.x);
    float3 v=float3(xy,signZ+n.y*n.y*f,-n.y);
#endif
#if RETURN_CONTROL >= 7
    float3 lp=0,rp=0;
    bool guided=rrGuide(p+.0003f*g,n,g,t,v,a,scene,b,lp,rp);
#endif
#if RETURN_CONTROL == 1 || RETURN_CONTROL >= 7
#if RETURN_CONTROL >= 7
    if(!guided)
#endif
    {
    // Conventional randomized cosine spiral, independent donor sky.
    float2 shift=rrPair(key,0);
    #pragma clang loop unroll(disable)
    for(uint i=0;i<SURFACE_BOUNCE;i++){
        float3 w=cosineDirection(n,(i+shift.x)/float(SURFACE_BOUNCE),fract(i*.618033989f+shift.y));
        if(dot(g,w)>0){Landing h;surfaceSample(rrPair(key,2+2*i),p,g,w,a,z,scene,b,sum,h);}
    }
    return sum/float(SURFACE_BOUNCE);
    }
#endif
#if RETURN_CONTROL != 1
    float shift=rrU(key,0);
    #pragma clang loop unroll(disable)
    for(uint i=0;i<SURFACE_BOUNCE;i++){
        uint base=1+i*16;
        float x=2*((float(i)+shift)/float(SURFACE_BOUNCE))-1;
        float3 k=n*sqrt(max(0.f,1-x*x))+v*x;
        float2 cut=float2(-halfPi/3,halfPi/3);
        float4 left=0,right=0;
#if RETURN_CONTROL >= 8
        cut=atan(-float2(dot(k,lp),dot(k,rp))/float2(dot(t,lp),dot(t,rp)));
#else
        // The cheap path uses geometry only. Full mode fits two radiances
        // including independently sampled donor sky. No pilot is reused as
        // a residual sample. Each pilot boundary points toward the other.
        for(int j=0;j<2;j++){
            float s=j?-1.f:1.f;
            float3 w=normalize(k-s*t);
            float4 value=0;
            Landing h={};
            if(dot(g,w)>0){
#if RETURN_CONTROL == 3
                surfaceSample(rrPair(key,base+2*j),p,g,w,a,z,scene,b,value,h);
#else
                h=land(scene,p+.0003f*g,w,b.v,b.ix,b.starts,b.b,a);
                if(!h.hit)value=sky;
#endif
                if(h.hit)cut[j]=s*rrUpper(p+.0003f*g,k,s*t,h,b);
            }
            if(j)right=value;else left=value;
        }
#endif
        // Overlapping predictions get a single cut. Neither pilot claims
        // real ownership between the rays. Always preserve the full domain.
        bool gap=cut.x<cut.y;
        if(!gap)cut=float2(.5f*(cut.x+cut.y));
#if RETURN_CONTROL >= 6
        // Only spend three correction paths on a narrow predicted opening.
        // Otherwise draw the exact conditional cosine law cheaply. A coordinate
        // of a uniform point on S^3 has density 2 sqrt(1-y^2)/pi. With
        // y=sin(theta), this is precisely the required angular measure.
        if(!gap||cut.y-cut.x>.08f){
            float2 uv=rrPair(key,base+4);
            float y=sqrt(uv.x)*cos(6.283185307f*uv.y);
            float3 w=normalize(k*sqrt(max(0.f,1-y*y))+t*y);
            if(dot(g,w)>0){
                Landing h;
                surfaceSample(rrPair(key,base+6),p,g,w,a,z,scene,b,sum,h);
            }
            continue;
        }
#endif
        float4 edges=float4(-halfPi,cut,halfPi);
        for(int j=0;j<3;j++){
            float lo=edges[j],hi=edges[j+1];
            if(hi<=lo)continue;
            float u=rrU(key,base+4+3*j),jac=1;
#if RETURN_CONTROL == 5
            // Warp toward the brighter cosine end. The Jacobian is >= .08.
            float a0=cos(lo),a1=cos(hi);
            float skew=.92f*(a0*a0-a1*a1)/(a0*a0+a1*a1+1e-6f);
            jac+=skew*(1-2*u);
            u+=skew*u*(1-u);
#endif
            float theta=mix(lo,hi,u);
            float c=cos(theta);
            float3 w=normalize(k*c+t*sin(theta));
            float4 value=0;
            if(dot(g,w)>0){
                Landing h;
                surfaceSample(rrPair(key,base+5+3*j),p,g,w,a,z,scene,b,value,h);
            }
            float4 control=j==0?left:j==1?sky:right;
#if RETURN_CONTROL == 5
            // A wide inferred opening is often a triangle seam. A false
            // sky prediction there has a large signed correction variance.
            if(j==1&&hi-lo>.08f&&(left.a==0||right.a==0))control=0;
#elif RETURN_CONTROL == 2
            control=0;
#endif
            sum+=rrMass(lo,hi)*control+jac*(hi-lo)*.6366197723675814f*c*c*(value-control);
        }
    }
#endif
    return sum/float(SURFACE_BOUNCE);
}
