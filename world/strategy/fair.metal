// On the unit emitter sphere y, w = normalize(d + r*y).
// m's bits classify dot(edge,d + r*y - launchBias) >= 0.
// Add the front cap as another plane. Integrate only exposed
// differences, once per directed circular arc, including holes.
struct FairPlane {float3 n;float h;};
inline FairPlane fairPlane(SourceCap a,thread const DomainMask &m,uint i){
    float r=sqrt(a.r2);
    if(i==m.size)return {-a.k,r/a.dist};
    float3 n=normalize(m.edge[i]);
    return {n,dot(n,.0003f*a.N-a.d)/r};
}
inline int fairVisible(uint bits,uint cap,uint truth){
    return ((bits&cap)!=0u)&&!((truth>>(bits&(cap-1)))&1u);
}
inline float3 fairGauge(float3 c,float3 b,float3 f,float3 k,float p){
    float u=cos(p),v=sin(p);
    float3 q=c+b*u+f*v,dq=f*u-b*v;
    float inv=rsqrt(dot(q,q));
    float3 w=q*inv,dw=(dq-w*dot(dq,w))*inv;
    return cross(w-k,dw);
}
// Gauss-Legendre along the boundary. Subtracting k before crossing
// removes a zero closed integral and limits cancellation on tiny lamps.
inline float3 fairGauss(float3 c,float3 b,float3 f,float3 k,float l,float h){
    float t=.5f*(l+h),s=.5f*(h-l);
    constexpr float2 rule[]={{.8611363115940526f,.3478548451374538f},
                              {.3399810435848563f,.6521451548625461f}};
    float3 sum=0;
    for(uint j=0;j<2;j++){
        float x=s*rule[j].x;
        sum+=rule[j].y*(fairGauge(c,b,f,k,t-x)+fairGauge(c,b,f,k,t+x));
    }
    return sum*s;
}
// Closed Stokes primitive. b is parallel to the transverse part of c.
// Divide by |q|^2 = A+B*cos(p)+C*sin(p), after rotating by atan2(C,B).
// Use the stabilized quadrature on small divisors or short arcs.
inline float3 fairClosed(float3 c,float3 b,float3 f,float3 k,float l,float h){
    float a=dot(c,c)+dot(b,b),x=2*dot(c,b),y=2*dot(c,f),d=length(float2(x,y));
    if(d<.075f*a||h-l<.04f||a<=d)return fairGauss(c,b,f,k,l,h);
    float3 v=(x*b+y*f)/d,u=(x*f-y*b)/d;
    float t=atan2(y,x);
    float p=l-t,q=h-t;
    float g=sqrt(a-d),j=sqrt(a+d);
    float2 z=float2(j*cos(.5f*p),g*sin(.5f*p)),w=float2(j*cos(.5f*q),g*sin(.5f*q));
    float one=2*atan2(max(0.f,z.x*w.y-z.y*w.x),dot(z,w))/(g*j);
    if(h-l>2*M_PI_F-1e-5f)one=2*M_PI_F/(g*j);
    float co=(h-l-a*one)/d,si=log((a+d*cos(p))/(a+d*cos(q)))/d;
    float3 delta=normalize(c+v*cos(q)+u*sin(q))-normalize(c+v*cos(p)+u*sin(p));
    return cross(v,u)*one+cross(c,u)*co-cross(c,v)*si-cross(k,delta);
}
// Pull the spherical area form back to each oriented fan from k.
// q(t,p)=k+t*(w(p)-k); det(q,q_t,q_p)/|q|^3 =
// t*dot(k,cross(w,dw/dp))/|q|^3. Shared spokes cancel even
// across holes. The radial integrand includes the full material.
template<uint R>
inline float3 fanPoint(SourceCap a,float3 c,float3 b,float3 f,float p){
    float u=cos(p),v=sin(p);
    float3 q=c+b*u+f*v,dq=f*u-b*v;
    float inv=rsqrt(dot(q,q));float3 w=q*inv;
    float jac=dot(a.k,cross(w-a.k,dq))*inv;
    float3 result=0;
    for(uint i=0;i<R;i++){
        float t=R==1?2.f/3.f:(R==2?.5f+(float(i)-.5f)*.57735026919f:.5f+(float(i)-1)*.38729833462f);
        float weight=R==1?.5f:(R==2?.5f*t:t*(i==1?.44444444444f:.27777777778f));
        float3 q0=mix(a.k,w,t);
        float l=rsqrt(dot(q0,q0));
        result+=weight*l*l*l*sourceBRDF(a,q0*l);
    }
    return jac*result;
}
template<uint R>
inline float3 fanIntegral(SourceCap a,float3 c,float3 b,float3 f,float l,float h){
    float t=.5f*(l+h),s=.5f*(h-l);
    constexpr float2 rule[]={{.8611363115940526f,.3478548451374538f},
                              {.3399810435848563f,.6521451548625461f}};
    float3 sum=0;
    for(uint j=0;j<2;j++){
        float x=s*rule[j].x;
        sum+=rule[j].y*(fanPoint<R>(a,c,b,f,t-x)+fanPoint<R>(a,c,b,f,t+x));
    }
    return sum*(2*s); // vector area carries an extra one half
}
template<uint Panels,bool Closed,uint Fan=0>
inline float3 fairEdge(SourceCap a,thread const DomainMask &m,uint lane,thread bool &bad){
    uint i=lane/Panels,part=lane%Panels;
    if(i>m.size)return 0;
    FairPlane p=fairPlane(a,m,i);
    if(abs(p.h)>=1)return 0;
    float3 n=p.n,up=abs(n.z)<.8f?float3(0,0,1):float3(0,1,0);
    float3 U=normalize(cross(up,n)),V=cross(n,U);
    float rho=sqrt(max(0.f,1-p.h*p.h));
    float3 b=rho*U,f=rho*V,c=p.h*n;
    float cut[9];uint flip[8],nc=0,bits=0;
    uint pos=1u<<i,neg=0;
    for(uint j=0;j<=m.size;j++)if(j!=i){
        if(i<m.size&&j<m.size){
            bool same=all(m.edge[i]==m.edge[j]),opposite=all(m.edge[i]==-m.edge[j]);
            if(same||opposite){
                if(j<i)return 0;
                if(same)pos|=1u<<j;else neg|=1u<<j;
                continue;
            }
        }
        FairPlane e=fairPlane(a,m,j);
        float x=dot(e.n,b),y=dot(e.n,f),v=e.h-dot(e.n,c),r=length(float2(x,y));
        if(r<2e-6f&&abs(v)<4e-6f){bad=true;return 0;}
        if(v<=-r){bits|=1u<<j;continue;}
        if(v>=r)continue;
        float mid=atan2(y,x),w=acos(clamp(v/r,-1.f,1.f));
        float l=fract((mid-w)*(.5f*invPi)),h=l+w*invPi;
        if(h>=1)bits|=1u<<j;
        for(uint k=0;k<2;k++){
            float pos=(k?fract(h):l)*(2*M_PI_F);
            uint t=nc++;
            while(t&&cut[t-1]>pos){cut[t]=cut[t-1];flip[t]=flip[t-1];--t;}
            cut[t]=pos;flip[t]=1u<<j;
        }
    }
    cut[nc]=2*M_PI_F;
    float3 sum=0;
    float prev=0,ratio=sqrt(a.r2)/a.dist;
    uint cap=1u<<m.size;
    for(uint t=0;t<=nc;t++){
        float l=prev,h=cut[t];prev=h;
        // Increasing angle puts positive side to left on emitter.
        // Projection from its near side reverses orientation.
        int jump=fairVisible(bits|neg,cap,m.truth)-fairVisible(bits|pos,cap,m.truth);
        if(t<nc)bits^=flip[t];
        if(!jump||h<=l)continue;
        float s=(h-l)/Panels;l+=s*part;h=l+s;
        float3 C=a.k+ratio*c,B=ratio*b,F=ratio*f;
        if(Fan)sum+=float(jump)*fanIntegral<(Fan?Fan:1u)>(a,C,B,F,l,h);
        else sum+=float(jump)*(Closed?fairClosed(C,B,F,a.k,l,h):fairGauss(C,B,F,a.k,l,h));
    }
    return sum*(.25f*invPi/a.cap);
}
inline bool nominalOpen(thread const DomainMask &m,float3 seg){
    uint bits=0;
    for(uint j=0;j<m.size;j++)if(dot(m.edge[j],seg)>=0)bits|=1u<<j;
    return !((m.truth>>bits)&1u);
}
// Same ambiguity bands, conditional inverse-length sampling. The
// optionally subtracted directional linear control integrates by Stokes.
template<uint Count,bool Warp,bool Trace>
inline float3 fairResidual(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,float3 coef){
    float3 sum=0;
    for(uint j=simd_prefix_exclusive_sum(1u);j<Count;j+=32){
        float x=(j+.5f)/Count;
        float q=a.cap*(Warp?.5f*(1-cos(M_PI_F*x)):x),z=1-q;
        float s=sqrt(q*(2-q)),t=a.dist*z-sqrt(max(0.f,a.r2-a.d2*s*s));
        float weight=Warp?.5f*M_PI_F*sin(M_PI_F*x):1;
        float3 open,test;
        float2 mass=splitArc(a,m,q,t,fract((j+.5f)*.61803398875f),open,test);
        if(mass.x>0){
            float3 seg=t*open-.0003f*a.N;
            float3 v=0;
            if((!Trace&&sampleSupport(2,m,seg)==2)||bandClear(scene,a.origin,seg))v=sourceBRDF(a,open);
            if(nominalOpen(m,seg))v-=coef*dot(a.N,open);
            sum+=mass.x*weight*v;
        }
        if(mass.y>0){
            float3 seg=t*test-.0003f*a.N;
            float3 v=0;
            if(bandClear(scene,a.origin,seg))v=sourceBRDF(a,test);
            if(nominalOpen(m,seg))v-=coef*dot(a.N,test);
            sum+=mass.y*weight*v;
        }
    }
    return simd_sum(sum)/float(Count);
}
template<uint Panels,uint Count,bool Closed,bool Trace>
inline float3 boundary(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,device const float2 *angles){
    bool bad=false;
    float3 v=fairEdge<Panels,Closed>(a,m,simd_prefix_exclusive_sum(1u),bad);
    v=simd_sum(v);
    float nz=dot(a.N,v);
    // Decline degeneracies, malformed moments and support too close to
    // cancellation to resolve safely. Never infer darkness from this.
    if(simd_any(bad)||!all(isfinite(v))||nz<1e-6f||nz>1.0001f||dot(v,a.k)<=0)
        return ringRule<64,true>(scene,a,m,angles);
    float3 w=normalize(v);
    float3 coef=sourceBRDF(a,w)/max(1e-8f,dot(a.N,w));
    float3 result=coef*nz;
    if(Count)result+=fairResidual<(Count?Count:1u),false,Trace>(scene,a,m,coef);
    return result;
}
template<uint Count,bool Warp>
inline float3 inverseRule(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,device const float2 *angles){
    return fairResidual<Count,Warp,false>(scene,a,m,float3(0));
}
template<uint Count>
inline float3 maskedRule(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,device const float2 *angles){
    float3 sum=0;
    for(uint j=simd_prefix_exclusive_sum(1u);j<Count;j+=32){
        float q=(j+.5f)/Count;float3 w;
        float3 seg=sourceSegment(a,q,sqrt(q)*(angles[j].x*a.X+angles[j].y*a.Y),w);
        uint status=sampleSupport(2,m,seg);
        if(status==2||(!status&&bandClear(scene,a.origin,seg)))sum+=sourceBRDF(a,w);
    }
    return simd_sum(sum)/float(Count);
}
// Independent full-support signed correction. Each shifted hardware
// draw integrates true segment response minus the linear predictor
// at exactly that direction, including negative corrections.
template<uint Count>
inline float3 corrected(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,device const float2 *angles){
    bool bad=false;
    float3 v=fairEdge<4,false>(a,m,simd_prefix_exclusive_sum(1u),bad);
    v=simd_sum(v);
    float nz=dot(a.N,v);
    bool valid=!simd_any(bad)&&all(isfinite(v))&&nz>1e-6f&&nz<1.0001f&&dot(v,a.k)>0;
    float3 w=valid?normalize(v):a.k;
    float3 coef=valid?sourceBRDF(a,w)/max(1e-8f,dot(a.N,w)):float3(0);
    uint seed=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.z))^123417u);
    float3 sum=0;
    for(uint j=simd_prefix_exclusive_sum(1u);j<Count;j+=32){
        float2 uv=sourceSite(j,Count,seed);float p=2*M_PI_F*uv.y;
        float3 wi,seg=sourceSegment(a,uv.x,sqrt(uv.x)*(cos(p)*a.X+sin(p)*a.Y),wi);
        if(bandClear(scene,a.origin,seg))sum+=sourceBRDF(a,wi);
        if(nominalOpen(m,seg))sum-=coef*dot(a.N,wi);
    }
    return (valid?coef*nz:float3(0))+simd_sum(sum)/Count;
}

// Diagnostics only. Pass validity, ambiguous geometry and normalized
// cosine moment in separate channels, with ordinary light scale undone
// by the consumer.
inline float3 fairStatus(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,device const float2 *angles){
    bool bad=false;
    float3 v=fairEdge<4,false>(a,m,simd_prefix_exclusive_sum(1u),bad);
    v=simd_sum(v);
    float nz=dot(a.N,v);
    bool fail=simd_any(bad)||!all(isfinite(v))||nz<1e-6f||nz>1.0001f||dot(v,a.k)<=0;
    return float3(fail?1:0,simd_any(bad)?1:0,nz);
}
// An equal-input positive sampler with a low-discrepancy pair for
// the clear azimuth and a shared single uncertain-band hardware draw.
template<uint Count>
inline float3 pairedRule(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,device const float2 *angles){
    float3 sum=0;
    for(uint j=simd_prefix_exclusive_sum(1u);j<Count;j+=32){
        float q=(j+.5f)*a.cap/Count,z=1-q,s=sqrt(q*(2-q)),t=a.dist*z-sqrt(max(0.f,a.r2-a.d2*s*s));
        float3 w,v,test;float u=fract((j+.5f)*.61803398875f);
        float2 mass=pairedSplit(a,m,q,t,u,w,v,test);
        if(mass.x>0){
            float3 x=t*w-.0003f*a.N,y=t*v-.0003f*a.N;
            if(sampleSupport(2,m,x)==2||bandClear(scene,a.origin,x))sum+=.5f*mass.x*sourceBRDF(a,w);
            if(sampleSupport(2,m,y)==2||bandClear(scene,a.origin,y))sum+=.5f*mass.x*sourceBRDF(a,v);
        }
        if(mass.y>0&&bandClear(scene,a.origin,t*test-.0003f*a.N))sum+=mass.y*sourceBRDF(a,test);
    }
    return simd_sum(sum)/Count;
}

// Apply the same uncertainty-band hardware and same representative
// guard as the radial estimators. Correct only mismatches relative
// to the nominal predicate already integrated over the closed fan.
template<uint Panels,uint Radial,uint Check>
inline float3 fanRule(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,device const float2 *angles){
    uint lane=simd_prefix_exclusive_sum(1u);
    bool bad=false;
    float3 v=fairEdge<Panels,false,Radial>(a,m,lane,bad);
    v=simd_sum(v);
    if(simd_any(bad)||!all(isfinite(v))||any(v< -1e-6f)||all(v<=1e-9f))
        return ringRule<64,true>(scene,a,m,angles);
    float3 correction=0;
    for(uint j=lane;j<Check;j+=32){
        float q=(j+.5f)*a.cap/float(Check?Check:1u),z=1-q,s=sqrt(q*(2-q));
        float t=a.dist*z-sqrt(max(0.f,a.r2-a.d2*s*s));
        float3 w,test;
        float2 mass=splitArc(a,m,q,t,fract((j+.5f)*.61803398875f),w,test);
        if(mass.x>0){
            float3 seg=t*w-.0003f*a.N;
            if(sampleSupport(2,m,seg)!=2){
                float delta=float(bandClear(scene,a.origin,seg))-float(nominalOpen(m,seg));
                correction+=mass.x*delta*sourceBRDF(a,w);
            }
        }
        if(mass.y>0){
            float3 seg=t*test-.0003f*a.N;
            float delta=float(bandClear(scene,a.origin,seg))-float(nominalOpen(m,seg));
            correction+=mass.y*delta*sourceBRDF(a,test);
        }
    }
    return v+simd_sum(correction)/float(Check?Check:1u);
}
// At long counts the old floating-point j*turn loses azimuth bits.
// Rotate pretabulated double-generated unit vectors instead.
template<uint Shift>
inline float3 deeper(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,device const float2 *angles){
    uint seed=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^
                         sourceHash(as_type<uint>(a.origin.z))^(Shift==1?8239843u:8714541u));
    float2 shift=float2(uint2(seed,sourceHash(seed+0x9e3779b9u))>>8)*0x1p-24f;
    float p=shift.y*(2*M_PI_F),c=cos(p),s=sin(p);
    float3 sum=0,carry=0;
    for(uint j=simd_prefix_exclusive_sum(1u);j<65536;j+=32){
        float q=fract((j+.5f)/65536.f+shift.x);float2 t=angles[j];
        float3 v=sourceDisk(scene,a,q,sqrt(q)*((c*t.x-s*t.y)*a.X+(s*t.x+c*t.y)*a.Y));
        float3 add=v-carry,next=sum+add;
        carry=(next-sum)-add;sum=next;
    }
    return simd_sum(sum)/65536.f;
}

// Signed visibility repair. A surviving source segment has t in
// [dist-radius, sqrt(dist^2-radius^2)]. Enclose the entire moving
// uncertainty interval in n.w, then sample the cap intersection of
// that thin spherical zone. Earlier zones own overlap.
inline float2 fairZone(SourceCap a,float3 n,float eps=2.5e-6f){
    float r=sqrt(a.r2),nearT=a.dist-r,farT=sqrt(max(0.f,a.d2-a.r2));
    float d=.0003f*dot(n,a.N);
    float2 z=float2(d/nearT,d/farT);
    float pad=eps*(1+.0003f/nearT);
    return clamp(float2(min(z.x,z.y)-pad,max(z.x,z.y)+pad),-1.f,1.f);
}
inline bool fairInside(float z,float2 limits){return z>=limits.x&&z<=limits.y;}
template<uint Count,bool Wide=false>
inline float3 zoneResidual(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m){
    uint lane=simd_prefix_exclusive_sum(1u);
    float3 sum=0;
    uint seed=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.z))^1357911u);
    for(uint j=lane;j<m.size*Count;j+=32){
        uint i=j/Count;
        float3 n=normalize(m.edge[i]);
        float2 limits=fairZone(a,n,Wide?1.2e-5f:2.5e-6f);
        float2 uv=sourceSite(j%Count,Count,seed+i);
        float z=mix(limits.x,limits.y,uv.x),s=sqrt(max(0.f,1-z*z));
        float3 k=a.k,u=k-dot(k,n)*n;
        float h=length(u);
        u=h>1e-6f?u/h:normalize(cross(n,abs(n.z)<.8f?float3(0,0,1):float3(0,1,0)));
        float3 v=cross(n,u);
        float rem=2*a.cap-length_squared(z*n+s*u-k);
        if(rem<=0)continue;
        float angle=2*asin(sqrt(min(1.f,rem/max(1e-30f,4*s*h))));
        float p=(2*uv.y-1)*angle;
        float3 w=z*n+s*(cos(p)*u+sin(p)*v);
        bool covered=false;
        for(uint k0=0;k0<i;k0++){
            float3 first=normalize(m.edge[k0]);
            covered|=fairInside(dot(first,w),fairZone(a,first,Wide?1.2e-5f:2.5e-6f));
        }
        if(covered)continue;
        float t=dot(a.d,w)-sqrt(max(0.f,a.r2-length_squared(cross(a.d,w))));
        float3 seg=t*w-.0003f*a.N;
        float delta=float(bandClear(scene,a.origin,seg))-float(nominalOpen(m,seg));
        float weight=(limits.y-limits.x)*angle*invPi/a.cap;
        sum+=sourceBRDF(a,w)*(delta*weight);
    }
    return simd_sum(sum)/float(Count);
}
template<uint Panels,uint Radial,uint Count>
inline float3 zoneRule(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,device const float2 *angles){
    bool bad=false;
    float3 v=fairEdge<Panels,false,Radial>(a,m,simd_prefix_exclusive_sum(1u),bad);
    v=simd_sum(v);
    if(simd_any(bad)||!all(isfinite(v)))return ringRule<64,true>(scene,a,m,angles);
    if(!Radial){
        float d=dot(a.N,v);
        if(d<=0||d>1.0001f)return ringRule<64,true>(scene,a,m,angles);
        float3 w=normalize(v);v=sourceBRDF(a,w)*d/max(1e-8f,dot(a.N,w));
    }
    return v+zoneResidual<Count>(scene,a,m);
}
// Absolute disagreements away from the repair zones, measured
// independently at the long hardware directions. No cancellation.
template<uint Shift>
inline float3 outside(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,device const float2 *angles){
    uint seed=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^
                         sourceHash(as_type<uint>(a.origin.z))^(Shift==1?8239843u:8714541u));
    float2 shift=float2(uint2(seed,sourceHash(seed+0x9e3779b9u))>>8)*0x1p-24f;
    float p=shift.y*(2*M_PI_F),c=cos(p),s=sin(p);
    float3 counts=0;
    for(uint j=simd_prefix_exclusive_sum(1u);j<65536;j+=32){
        float q=fract((j+.5f)/65536.f+shift.x);
        float2 t=angles[j];
        float3 w,seg=sourceSegment(a,q,sqrt(q)*((c*t.x-s*t.y)*a.X+(s*t.x+c*t.y)*a.Y),w);
        bool hardware=bandClear(scene,a.origin,seg),predicted=nominalOpen(m,seg);
        bool inZone=false;
        for(uint i=0;i<m.size;i++){
            float3 n=normalize(m.edge[i]);inZone|=fairInside(dot(n,w),fairZone(a,n));
        }
        float e=length(sourceBRDF(a,w));
        counts+=float3(inZone?(hardware!=predicted):0,!inZone&&hardware!=predicted,
                       (!inZone&&hardware!=predicted)?e:0.f);
    }
    return simd_sum(counts);
}

// Approximate only the predictor. Every original normal is within
// 8 microradians (chord distance) of its chosen signed representative.
// The widened correction therefore covers any extra sign change.
inline bool merged(thread DomainMask &m){
    bool changed=false;
    for(uint i=1;i<m.size;i++){
        float3 n=normalize(m.edge[i]);
        for(uint j=0;j<i;j++){
            float3 v=normalize(m.edge[j]);
            float sign0=dot(n,v)<0?-1.f:1.f;
            if(length(n-sign0*v)<=8e-6f){
                changed|=any(m.edge[i]!=sign0*m.edge[j]);
                m.edge[i]=sign0*m.edge[j];break;
            }
        }
    }
    return changed;
}
template<uint Panels,uint Radial,uint Count>
inline float3 snapRule(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &original,device const float2 *angles){
    DomainMask m=original;
    merged(m);
    bool bad=false;
    float3 v=fairEdge<Panels,false,Radial>(a,m,simd_prefix_exclusive_sum(1u),bad);
    v=simd_sum(v);
    if(simd_any(bad)||!all(isfinite(v)))return ringRule<64,true>(scene,a,original,angles);
    return v+zoneResidual<Count,true>(scene,a,m);
}
inline float3 snapStatus(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &original,device const float2 *angles){
    DomainMask m=original;
    bool changed=merged(m),bad=false;
    float3 v=fairEdge<4,false,2>(a,m,simd_prefix_exclusive_sum(1u),bad);
    v=simd_sum(v);
    return float3(simd_any(bad)||!all(isfinite(v))?1:0,changed?1:0,length(v));
}
// Separate disputed signs in one diagnostic acquisition.
template<bool Residual>
inline float3 disputedPart(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &original,device const float2 *angles){
    DomainMask m=original;merged(m);
    if(Residual)return zoneResidual<8,true>(scene,a,m);
    bool bad=false;
    return simd_sum(fairEdge<4,false,2>(a,m,simd_prefix_exclusive_sum(1u),bad));
}
