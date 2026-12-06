// Equal-solid-angle disk. Moments below are normalized by pi, so that the
// complete light has mass one. See POSITIVE.md for validity and correction.
struct PosMom {float3 l,q;}; // 1,x,y and xx,xy,yy
inline PosMom posFull(){return {float3(1,0,0),float3(.25f,0,.25f)};}
inline PosMom posDiff(PosMom a,PosMom b){return {a.l-b.l,a.q-b.q};}
inline float2 posRot(float2 x){return float2(-x.y,x.x);}
inline float3 posQuad(float2 x){return float3(x.x*x.x,x.x*x.y,x.y*x.y);}
inline float3 posSym(float2 x,float2 y){return float3(x.x*y.x,.5f*(x.x*y.y+x.y*y.x),x.y*y.y);}
inline void posChord(thread PosMom &m,float2 p,float2 q,float sign){
    float det=sign*invPi*dot(posRot(p),q);
    m.l+=det*float3(.5f,(p+q)*(1.f/6));
    m.q+=(det/12)*(posQuad(p)+posSym(p,q)+posQuad(q));
}
inline void posRim(thread PosMom &m,float a,float b){
    float d=b-a;
    float2 p=float2(cos(a),sin(a)),q=float2(cos(b),sin(b));
    m.l+=invPi*float3(.5f*d,-posRot(q-p)/3);
    float s=q.x*q.y-p.x*p.y;
    m.q+=(.125f*invPi)*float3(d+s,q.y*q.y-p.y*p.y,d-s);
}
// Segment x.n>=h. Integrate the smaller piece to avoid loss at closure.
inline PosMom posSmall(float2 n,float h){
    float t=sqrt(max(0.f,(1-h)*(1+h))),a=atan2(t,h),z=h*t;
    float mass=a-z,yy=(3*a-z*(5-2*h*h))/12;
    if(t<.2f){
        // 2*integral_0^t u²/sqrt(1-u²) du and its transverse moment
        float v=t*t;
        mass=t*v*(2.f/3+v*(1.f/5+v*(3.f/28+v*(5.f/72+v*35.f/704))));
        yy=t*v*v*(2.f/15+v*(1.f/21+v*(1.f/36+v*5.f/264)));
    }
    float xx=yy+2*z*t*t/3;
    return {invPi*float3(mass,2*t*t*t*n/3),invPi*(yy*float3(1,0,1)+(xx-yy)*posQuad(n))};
}
struct PosDisk {
    float2 n[4],strip[4];
    float h[4];
    uint count,truth;
};
inline bool posBuild(SourceCap a,thread const DomainMask &m,thread PosDisk &d){
    d.count=m.size;d.truth=m.truth;
    float near=a.dist-sqrt(a.r2),farT=a.dist*(1-a.cap);
    if(!(near>.001f&&a.cap>1e-8f&&a.cap<.94f))return false;
    float l=sqrt(2*a.cap),s=sqrt(a.cap*(2-a.cap));
    for(uint i=0;i<m.size;i++){
        float3 e=normalize(m.edge[i]);
        float2 n=float2(dot(e,a.X),dot(e,a.Y));float u=length(n);
        if(!(u>1e-6f))return false;
        d.n[i]=n/u;
        float z=dot(e,a.k),v=.0003f*dot(e,a.N);
        // On the disk w=(1-cap*|x|²)k + ell(x)*(x.X+x.Y).
        // A true sign change vs the surrogate requires n.x between lo,hi.
        float2 T=(v/u)*float2(1/(near*s),1/(farT*l));
        float2 Z=(z/u)*float2((1-a.cap)/s,1/l);
        float eps=3.5e-6f*(1+.0003f/near)/(u*s);
        float lo=min(T.x,T.y)-max(Z.x,Z.y)-eps;
        float hi=max(T.x,T.y)-min(Z.x,Z.y)+eps;
        // Centre the affine approximation at the emitter's projected limb.
        // Most area has t closer to the near pole than to the tangent.
        d.h[i]=v/(u*s*mix(near,farT,1.f/3))-.5f*(Z.x+Z.y);
        // Snap only predictor lines. Enclose the original sign in the
        // new normal coordinates by |delta n . x| <= |delta n|.
        for(uint j=0;j<i;j++){
            float sign0=dot(d.n[i],d.n[j])>=0?1.f:-1.f;
            float err=length(d.n[i]-sign0*d.n[j]);
            if(err+abs(d.h[i]-sign0*d.h[j])>2e-5f)continue;
            d.n[i]=sign0*d.n[j];d.h[i]=sign0*d.h[j];
            lo-=err;hi+=err;break;
        }
        d.strip[i]=clamp(float2(min(lo,d.h[i]),max(hi,d.h[i])),-1.f,1.f);
        if(!all(isfinite(float3(d.strip[i],d.h[i]))))return false;
    }
    return true;
}
inline uint posBits(thread const PosDisk &d,float2 x){
    uint b=0;
    for(uint j=0;j<d.count;j++)b|=uint(dot(d.n[j],x)>=d.h[j])<<j;
    return b;
}
inline bool posOpen(thread const PosDisk &d,float2 x){return !(d.truth&(1u<<posBits(d,x)));}
inline void posInsert(thread float *v,thread uint &count,float x){
    uint i=count++;
    while(i&&v[i-1]>x){v[i]=v[i-1];--i;}v[i]=x;
}
// Every chord is split only where another truth value can change.
// Equal (including reversed) predicates flip simultaneously, once.
inline void posInternal(thread const PosDisk &d,uint i,thread PosMom &m){
    float h=d.h[i];if(abs(h)>=1)return;
    float2 n=d.n[i],t=posRot(n),c=n*h;
    float span=sqrt((1-h)*(1+h)),v[5];uint count=0,pos=1u<<i,neg=0;
    for(uint j=0;j<d.count;j++)if(j!=i){
        bool same=all(n==d.n[j])&&h==d.h[j],opp=all(n==-d.n[j])&&h==-d.h[j];
        if(same||opp){if(j<i)return;if(same)pos|=1u<<j;else neg|=1u<<j;continue;}
        float den=dot(d.n[j],t);
        if(den==0)continue;
        float u=(d.h[j]-dot(d.n[j],c))/den;
        if(abs(u)<span)posInsert(v,count,u);
    }
    v[count]=span;
    float l=-span;
    for(uint j=0;j<=count;j++){
        float r=v[j];if(r<=l)continue;
        uint b=posBits(d,c+t*(.5f*(l+r)))&~(pos|neg);
        int jump=int((d.truth>>(b|pos))&1u)-int((d.truth>>(b|neg))&1u);
        if(jump)posChord(m,c+l*t,c+r*t,float(jump));
        l=r;
    }
}
// mode 0 automatic, 1 direct, 2 complement. Choose fewer rim intervals,
// breaking ties by swept angle. Complement reverses each interior jump.
inline PosMom posRims(thread const PosDisk &d,PosMom inner,uint mode,thread bool &minus){
    float cut[10];uint count=0;
    for(uint i=0;i<d.count;i++)if(abs(d.h[i])<1){
        float p=atan2(d.n[i].y,d.n[i].x),q=acos(d.h[i]);
        posInsert(cut,count,fract((p-q)*(.5f*invPi))*(2*M_PI_F));
        posInsert(cut,count,fract((p+q)*(.5f*invPi))*(2*M_PI_F));
    }
    cut[count]=2*M_PI_F;
    uint open=0,yes=0,no=0;float start=0,span=0;
    for(uint j=0;j<=count;j++){
        float end=cut[j],a=.5f*(start+end);if(end<=start)continue;
        if(posOpen(d,float2(cos(a),sin(a)))){open|=1u<<j;++yes;span+=end-start;}
        else ++no;
        start=end;
    }
    minus=mode==2||(mode==0&&(yes>no||(yes==no&&span>M_PI_F)));
    for(uint pass=0;pass<2;pass++){
        PosMom v=minus?PosMom{-inner.l,-inner.q}:inner;
        start=0;
        for(uint j=0;j<=count;j++){
            if(bool(open&(1u<<j))!=minus&&cut[j]>start)posRim(v,start,cut[j]);
            start=cut[j];
        }
        if(!minus)return v;
        if(v.l.x<.98f)return posDiff(posFull(),v);
        minus=false;
    }
    return {};
}
inline PosMom posMoment(thread const PosDisk &d,uint mode,bool fast,thread bool &minus){
    minus=false;
    if(!d.count)return posFull();
    if(fast&&d.count==1){
        if(abs(d.h[0])>=1)return posOpen(d,float2(0))?posFull():PosMom{};
        float side=d.h[0]>=0?1.f:-1.f;
        PosMom small=posSmall(side*d.n[0],abs(d.h[0]));
        bool plusOpen=!(d.truth&2u),negativeOpen=!(d.truth&1u);
        if(plusOpen==negativeOpen)return plusOpen?posFull():PosMom{};
        minus=plusOpen!=(side>0);
        return minus?posDiff(posFull(),small):small;
    }
    PosMom inner={};
    for(uint i=0;i<d.count;i++)posInternal(d,i,inner);
    return posRims(d,inner,mode,minus);
}
struct PosFit {float3 c,x,y,xx,xy,yy;};
inline float3 posValue(PosFit p,float2 z){
    return p.c+z.x*(p.x+z.x*p.xx+z.y*p.xy)+z.y*(p.y+z.y*p.yy);
}
inline float3 posApply(PosFit p,PosMom m){
    return m.l.x*p.c+m.l.y*p.x+m.l.z*p.y+m.q.x*p.xx+m.q.y*p.xy+m.q.z*p.yy;
}
inline float3 posW(SourceCap a,float2 z){
    float q=a.cap*dot(z,z);
    return (1-q)*a.k+sqrt(a.cap*(2-q))*(z.x*a.X+z.y*a.Y);
}
inline float3 posResponse(SourceCap a,float2 z){return sourceBRDF(a,posW(a,z));}
inline PosFit posFit(SourceCap a){
    // Axis cubature is exact through total degree three on the full disk.
    // A sixth value resolves the cross term for clipped support.
    constexpr float r=.816496580927726f;
    PosFit p={};p.c=sourceBRDF(a,a.k);
    float3 u=posResponse(a,float2(r,0)),v=posResponse(a,float2(-r,0));
    p.x=(u-v)*(.5f/r);p.xx=(.5f*(u+v)-p.c)*1.5f;
    u=posResponse(a,float2(0,r));v=posResponse(a,float2(0,-r));
    p.y=(u-v)*(.5f/r);p.yy=(.5f*(u+v)-p.c)*1.5f;
    p.xy=3*(posResponse(a,float2(.57735026919f))-posValue(p,float2(.57735026919f)));
    return p;
}

inline float3 posLight(PosFit p,PosMom visible,bool minus){
    float3 direct=posApply(p,visible);
    if(!minus)return direct;
    float3 full=p.c+.25f*(p.xx+p.yy);
    float3 lost=posApply(p,posDiff(posFull(),visible));
    float3 out=full-lost;
    // Prefer the direct evaluation where the RGB subtraction loses digits.
    return select(out,direct,abs(out)<.02f*(abs(full)+abs(lost)));
}
inline bool posValid(PosMom v){
    return all(isfinite(v.l))&&all(isfinite(v.q))&&v.l.x>=-1e-6f&&v.l.x<=1.000005f&&
        min(v.q.x,v.q.z)>=-2e-6f&&v.q.x+v.q.z<=v.l.x+3e-6f&&
        length(v.l.yz)<=v.l.x+3e-6f;
}
inline float2 posLattice(uint i,uint n,uint salt){
    float2 shift=float2(uint2(sourceHash(salt),sourceHash(salt+0x9e3779b9u))>>8)*0x1p-24f;
    return fract(shift+float2((float(i)+.5f)/float(n),float((i*2654435769u)>>8)*0x1p-24f));
}
inline float2 posUnit(float2 uv){
    float a=uv.y*(2*M_PI_F);
    return sqrt(uv.x)*float2(cos(a),sin(a));
}
inline uint posSeed(SourceCap a){
    return sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^
                      sourceHash(as_type<uint>(a.origin.z))^0x4563ad21u);
}
struct PosCost {uint draws,hardware,materials,positive,negative;};
// Estimate the material residual over the nominal aperture. This is
// separate from disagreement correction, where the original material
// multiplies both signs. No appearance inference from a dark draw.
inline float3 posMaterial(SourceCap a,thread const PosDisk &d,PosFit p,float2 x,thread PosCost &cost){
    if(!posOpen(d,x))return 0;
    ++cost.materials;
    return posResponse(a,x)-posValue(p,x);
}
// A stratum in each thin rectangle, clipped by rejection at the rim.
// Optional uniform component protects all omitted disagreement outside
// the geometric bands. Balance by the full overlapping proposal sum.
inline float3 posVisibility(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,
    thread const PosDisk &d,uint per,uint floorN,uint proposal,float2 x,bool geometry,thread PosCost &cost){
    if(dot(x,x)>1)return 0;
    float density=float(floorN);
    for(uint j=0;j<d.count;j++){
        float z=dot(d.n[j],x);float2 b=d.strip[j];
        if(b.y>b.x&&(proposal==j||(z>=b.x&&z<=b.y)))density+=float(per)*(.5f*M_PI_F)/(b.y-b.x);
    }
    if(density<=0)return 0;
    float3 w;float3 seg=sourceSegment(a,dot(x,x),x.x*a.X+x.y*a.Y,w);
    bool pred=posOpen(d,x),clear=true,query=true;
    if(geometry){
        // Equivalent to the pre-existing empirical band, only when the
        // complete mask is correct. Never combine with a hardware claim.
        uint bits=0;query=false;
        for(uint i=0;i<m.size;i++){
            float u=dot(m.edge[i],seg);
            bits|=uint(u>=0)<<i;
            query|=abs(u)<=2.5e-6f*(length(seg)+.0003f);
        }
        clear=!(m.truth&(1u<<bits));
    }
    if(query){
        float r=length(seg);clear=true;
        if(r>.0006f){
            intersector<triangle_data,instancing> pick;
            pick.assume_geometry_type(geometry_type::triangle);
            pick.force_opacity(forced_opacity::opaque);pick.accept_any_intersection(true);
            clear=pick.intersect(ray(a.origin,seg/r,.0002f,r-.0004f),scene,255).type==intersection_type::none;
            ++cost.hardware;
        }
    }
    if(clear==pred)return 0;
    if(clear)++cost.positive;else ++cost.negative;
    ++cost.materials;
    return (clear?1.f:-1.f)*sourceBRDF(a,w)/density;
}
template<uint Count,bool Floor,bool Geometry,bool Material>
inline float3 posCorrection(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,
        thread const PosDisk &d,PosFit p,uint lane,uint stride,thread PosCost &cost){
    if(!Count)return 0;
    uint seed=posSeed(a),floorN=Floor?max(1u,Count/8):0;
    uint per=(Count+max(1u,d.count)-1)/max(1u,d.count);
    float3 sum=0;
    if(Material){
        for(uint i=lane;i<Count;i+=stride){
            ++cost.draws;
            sum+=posMaterial(a,d,p,posUnit(posLattice(i,max(1u,Count),seed)),cost)/float(max(1u,Count));
        }
    }
    for(uint i=lane;i<floorN;i+=stride){
        ++cost.draws;
        sum+=posVisibility(scene,a,m,d,per,floorN,d.count,posUnit(posLattice(i,floorN,seed+2171u)),Geometry,cost);
    }
    // Interleave all rectangles across the group in a single batch.
    for(uint k=lane;k<per*d.count;k+=stride){
        uint j=k/per,i=k%per;
        float2 b=d.strip[j];if(b.y<=b.x)continue;
        ++cost.draws;
        float2 u=posLattice(i,per,seed+271u+j),n=d.n[j];
        float2 x=mix(b.x,b.y,u.x)*n+(2*u.y-1)*posRot(n);
        sum+=posVisibility(scene,a,m,d,per,floorN,j,x,Geometry,cost);
    }
    return sum;
}
