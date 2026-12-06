// Compile the actual World response rather than fitting sampled values.
// n = N.w, v = 1+V.w. Differentiate S = aa/(2 g(n) d(n,v)^2).
// Analytic first contact is a separate prerequisite, never implied here.
struct PosJet {float3 c,n,v,nn,nv,vv;};
inline PosJet posJet(SourceCap a){
    float n=dot(a.N,a.k),v=1+dot(a.V,a.k),k=1-a.aa,b=dot(a.N,a.V)+n;
    float w=sqrt(a.aa+k*n*n),g=n*a.gv+a.nv*w;
    float gn=(a.gv+a.nv*k*n/w)/g,gnn=a.nv*k*a.aa/(g*w*w*w);
    float d=1-.5f*k*b*b/v;
    float dn=-k*b/(v*d),dv=(1-d)/(v*d);
    float dnn=-k/(v*d),dnv=-dn/v,dvv=-2*dv/v;
    float ln=-gn-2*dn,lv=-2*dv;
    float S=.5f*a.aa/(g*d*d),Sn=S*ln,Sv=S*lv;
    float Snn=S*(ln*ln+gn*gn-gnn+2*(dn*dn-dnn));
    float Snv=S*(ln*lv+2*(dn*dv-dnv));
    float Svv=S*(lv*lv+2*(dv*dv-dvv));
    float t=sqrt(.5f*v),u=1-t,u3=u*u*u,u4=u3*u,h=.25f/t;
    float3 f=a.f0+(1-a.f0)*(u4*u);
    float3 fv=(1-a.f0)*(-5*u4*h);
    float3 fvv=(1-a.f0)*(h*h*(20*u3+5*u4/t));
    float3 C=a.diffuse+f*(S-a.diffuse),Cn=f*Sn,Cv=fv*(S-a.diffuse)+f*Sv;
    return {n*C,C+n*Cn,n*Cv,2*Cn+n*f*Snn,Cv+n*(fv*Sn+f*Snv),
            n*(fvv*(S-a.diffuse)+2*fv*Sv+f*Svv)};
}
inline float3 posJetClear(SourceCap a){
    // Exact first and second angular moments for the full normalized cap.
    // Use centred differences to avoid subtracting nearby unit vectors.
    PosJet p=posJet(a);float c=a.cap,n=dot(a.N,a.k),v=dot(a.V,a.k);
    float transverse=c*(.5f-c/6),axial=c*c/3-transverse;
    float nn=transverse+axial*n*n,nv=transverse*dot(a.N,a.V)+axial*n*v,vv=transverse+axial*v*v;
    return p.c-.5f*c*(p.n*n+p.v*v)+.5f*nn*p.nn+nv*p.nv+.5f*vv*p.vv;
}
inline PosFit posJetFit(SourceCap a){
    // Re-express the quadratic in the disk basis. The omitted terms
    // start at third order in angular extent, on smooth front support.
    PosJet p=posJet(a);float c=a.cap;
    float s=sqrt(2*c),x=s*dot(a.N,a.X),y=s*dot(a.N,a.Y);
    float u=s*dot(a.V,a.X),v=s*dot(a.V,a.Y);
    float3 axial=-c*(p.n*dot(a.N,a.k)+p.v*dot(a.V,a.k));
    return {p.c,p.n*x+p.v*u,p.n*y+p.v*v,
            axial+.5f*x*x*p.nn+x*u*p.nv+.5f*u*u*p.vv,
            x*y*p.nn+(x*v+y*u)*p.nv+u*v*p.vv,
            axial+.5f*y*y*p.nn+y*v*p.nv+.5f*v*v*p.vv};
}
