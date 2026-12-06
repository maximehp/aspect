// The guaranteed visible set induces moments constant over each active
// receiver domain. The transported frame, lobe, attenuation and material
// vary with position. Coefficients are re-evaluated at the true consumer.
inline void spApply(instance_acceleration_structure scene,BeamReader g,SourceCap a,float r,uint light,
                    thread LiveSet &live,thread float3 &sum){
    // SP_ENTER
    if(!g.domainId)return;
    device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);
    uint base=as_type<uint>(b[0].x),i=g.domainId-1;
    float3 delta=a.origin-b[base+2*i].xyz;
    if(any(abs(delta)>b[base+2*i+1].xyz))return;
    device const SpatialLaw &c=reinterpret_cast<device const DomainCell*>(b+base+2*tiles)[light*tiles+i].law;
    if(c.state.x!=1)return;
    bool ok=true;
    for(uint k=0;k<c.state.y;k++)ok&=dot(delta,c.guard[k].xyz)>c.guard[k].w;
    uint offset=ok?2:0;
    float4 m=c.moment[offset];
    // SP_ACCEPT
    bool fitted=false;
#if SP_FIT
    if(m.x>=24&&a.nv>.06f&&dot(a.N,a.d)>r&&
       sign(dot(a.plane,a.V))*dot(a.plane,a.d)>r*length(a.plane)&&
       a.cap<.14f*a.aa*max(.06f,1+dot(a.V,a.k))){
        // SP_PROBE
        Lobe v=fit(a);fitted=v.valid;
        if(fitted){
            sum+=linearTerms(v,m)+tensorTerm(v,c.moment[offset+1]);
            // Restore the central cosine-weighted response with its
            // transported vector moment. The omitted radial factor starts
            // at -cap³*x³/128. Axial and area terms already fit exactly.
            float4 radial=c.moment[4+uint(ok)];float h=a.cap;
            float2 tangent=sqrt(2*h)*(m.yz*(1-sqrt(1-.5f*h))
                                     -.25f*h*radial.xy-(h*h/32)*radial.zw);
            sum+=v.c*(dot(a.N,tangent.x*a.X+tangent.y*a.Y)/dot(a.N,a.k));
            // SP_FITTED
        }
    }
#endif
    for(uint k=0;k<SP_N;k++){
        uint clear=ok?c.openIf[k]:c.clear[k],dark=c.dark[k];
        // SP_CHECK
        live.w[k]&=~(clear|dark);
        if(!fitted)for(uint bits=clear;bits;bits&=bits-1){
            uint j=k*32+ctz(bits);
            float3 w=direction(a,node(j));
            sum+=sourceBRDF(a,w);
        }
    }
}
