// Final opaque display only. A symmetric RGB interval accumulates signed
// uncertainty. Tests use a lower bound on the retained centre, so subsequent
// nonnegative additions cannot make a previously admitted error unsafe.
inline bool fitsDisplay(float3 centre,float3 radius,float2 budget){
    return all(radius<=max(float3(budget.x),centre*budget.y));
}

inline float4 axisRead(texture3d<half> atlas,float3 uvw,uint k,float n){
    // Clamp before slab placement to prevent filtering into a neighbour.
    uvw.z=(uvw.z+float(2*k+uint(n<0)))*.125f;
    return float4(atlas.sample(grid,uvw));
}

inline float4 budgetShade(V v,float3 plane,float3 c,constant Draw &b,constant Frame &a,
 depth2d_array<float> z,texture3d<half> atlas
#ifdef COUNT_OPTICAL
 ,device atomic_uint *counters
#endif
 ){
    OPT_ADD(1,1);
    float3 eye=normalize(a.eye.xyz-v.p),N=normalize(v.n);
    if(dot(v.n,eye)<0)N=-N;
    float3 w=N*N;
    float escape=a.tint.w<=0?1:w.x+w.y+w.z;
    float3 ambient=a.ambient.rgb*escape*(c+.04f),e=0;
#ifdef ENVELOPE
    float3 debt=0;
    bool admit=all(c>=0)&&b.mrc.y>.05f;
#endif
    if(a.tint.w>0){
        OPT_ADD(2,1);
        float3 uvw=(clamp((v.p-a.lo.xyz)/a.extent.xyz,0.f,1.f)*(GRID-1)+.5f)/GRID;
        uint j=w.x>=max(w.y,w.z)?0:(w.y>=w.z?1:2);
        float4 d=axisRead(atlas,uvw,j,N[j]);
        OPT_ADD(3,1);
        float3 terms[3]={};
        terms[j]=w[j]*d.rgb;
        float tail=w[(j+1)%3]+w[(j+2)%3];
#ifdef ENVELOPE
        float3 radius=c*tail*(d.a*1.002f+6.1e-5f);
        if(admit&&tail>0&&d.a<65504&&fitsDisplay(b.emission.rgb+(terms[j]*c+ambient),radius,b.optics.xy)){
            debt=radius;
            tail=0;
            OPT_ADD(4,1);
        }
#endif
        if(tail>0){
            for(uint k=0;k<3;k++)if(k!=j&&w[k]>0){
                terms[k]=w[k]*axisRead(atlas,uvw,k,N[k]).rgb;
                OPT_ADD(3,1);
            }
        }
        e=terms[0]+terms[1]+terms[2];
    }
    float3 base=b.emission.rgb+(e*c+ambient),direct=0;
    float nv=max(dot(N,eye),.001f),aa=b.mrc.x;
    float gv=sqrt(nv*nv*(1-aa)+aa),side=dot(plane,eye);
    for(uint i=0;i<uint(a.lightCount);i++){
        float3 d=a.light[i].xyz-v.p;
        float d2=max(dot(d,d),1e-7f);
        float3 l=d*rsqrt(d2);
        float nl=saturate(dot(N,l));
        if(nl<=0||dot(plane,l)*side<0)continue;
        OPT_ADD(6,1);
#ifdef ENVELOPE
        // Bound the complete lamp before shadow filtering or GGX evaluation.
        // D uses n.h squared, n.l G <= .5/(gv+nv), and F mixes [c,D G].
        float3 h=eye+l;
        float h2=dot(h,h),t=max(dot(N,h),0.f);
        float den=1+(aa-1)*saturate(t*t/max(h2,1e-12f)+2e-5f);
        float spec=.5f*aa/(max(den*den,1e-12f)*(gv+nv));
        float3 radius=debt+a.power[i].rgb*(1.002f*invPi/d2)*max(nl*c,spec);
        if(admit&&h2>1e-8f&&fitsDisplay(base+direct,radius,b.optics.xy)){
            debt=radius;
            OPT_ADD(7,1);
            continue;
        }
#endif
        float vis=visibility(z,-d,i,nl);
        if(vis==0){OPT_ADD(5,1);continue;}
        float3 H=normalize(eye+l);
        float nh=saturate(dot(N,H)),vh=saturate(dot(eye,H));
        float denom=nh*nh*(aa-1)+1;
        float D=aa/max(denom*denom,1e-12f);
        float G=.5f/max(nl*gv+nv*sqrt(nl*nl*(1-aa)+aa),1e-7f);
        float F=.04f+.96f*pow(1-vh,5.f);
        direct+=a.power[i].rgb*(nl*vis*invPi/d2)*((1-F)*c+D*G*F);
    }
    return float4(opticalDisplay(base+direct),1);
}
