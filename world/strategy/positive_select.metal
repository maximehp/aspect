// Local smoothness proxy. Let cap = 1-cos(theta), u=1+V.k,
// d=1-(1-aa)*(N.H)^2. The half-vector differential magnifies
// directional changes by at most ~1/sqrt(2u) near the centre.
// Compare its squared angular excursion to d, the local lobe scale.
// Empirical threshold, without a global error or coverage guarantee.
inline float3 posRisk(SourceCap a){
    float u=max(1e-8f,1+dot(a.V,a.k));
    float h=saturate(dot(a.N,a.V+a.k)*rsqrt(2*u));
    float d=max(a.aa,1-(1-a.aa)*h*h);
    return float3(a.cap/(u*d),a.cap,a.aa);
}
inline float3 posRiskRecord(instance_acceleration_structure scene,SourceCap a,
        thread const DomainMask &,device const float2 *){return posRisk(a);}
template<uint Milli,uint Cheap>
inline float3 posSelect(instance_acceleration_structure scene,SourceCap a,
        thread const DomainMask &m,device const float2 *angles){
    if(posRisk(a).x>float(Milli)*.001f)return posScalar<6,false,0,3>(scene,a,m,angles);
    if(Cheap==1)return posScalar<3,false,0,2>(scene,a,m,angles);
    if(Cheap==2)return posScalar<1,false,0,1>(scene,a,m,angles);
    return posScalar<2,false>(scene,a,m,angles);
}
