// Constant two-arc specialization. One signed physical edge remains after
// coincident/antipodal predicates are folded through the original truth.
// Integrate the rim in closed form. Parameterize only the exposed part of
// the actual, displaced edge circle, without event sorting or interior rays.
inline bool posSingle(SourceCap a,thread const DomainMask &m,thread PosMom &v,thread bool &minus){
    if(!m.size)return false;
    float3 n=m.edge[0];uint pos=0,neg=0;
    for(uint i=0;i<m.size;i++){
        if(all(m.edge[i]==n))pos|=1u<<i;
        else if(all(m.edge[i]==-n))neg|=1u<<i;
        else return false;
    }
    bool p=!(m.truth&(1u<<pos)),q=!(m.truth&(1u<<neg));
    if(p==q)return false;
    n=(p?1.f:-1.f)*normalize(n);
    float r=sqrt(a.r2),s=r/a.dist,c=1-a.cap;
    float h=dot(n,.0003f*a.N-a.d)/r,nk=dot(n,a.k);
    float2 axis=float2(dot(n,a.X),dot(n,a.Y));float t=length(axis);
    if(!(abs(h)<1&&t>1e-6f))return false;
    float rim=(h+s*nk)/(c*t);
    minus=rim<0;
    if(minus){n=-n;h=-h;nk=-nk;axis=-axis;rim=-rim;}
    float rho=sqrt(1-h*h),chord=(s+h*nk)/(rho*t);
    if(!(rim<1&&abs(chord)<1))return false;
    float l=atan2(axis.y,axis.x),w=acos(rim);
    PosMom u={};posRim(u,l-w,l+w);
    float3 b=rho*(nk*n-a.k)/t,f=cross(n,b);
    float end=acos(chord);
    // Two four-point panels. All positions depend only on the light
    // and the shared aperture. No material evaluation inside the arc.
    curvedArc(a,a.k+s*h*n,s*b,s*f,-end,0,-1,false,u);
    curvedArc(a,a.k+s*h*n,s*b,s*f,0,end,-1,false,u);
    v=minus?posDiff(posFull(),u):u;
    return posValid(v)&&(!minus||v.l.x>=.02f);
}
