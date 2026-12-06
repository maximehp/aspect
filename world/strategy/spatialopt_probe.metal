// Independent material and geometric diagnostics. No answers feed the renderer.
inline bool spRestrict(device const float4 *b,device const SpatialLaw &c,SourceCap a,
                       float r,uint j,float3 seg,bool ok,bool pointOnly){
    device const float4 *p=b+2*as_type<uint>(b[1].w);
    float pad=6e-6f*(1+length(a.origin)+a.dist);
    float4 ep=float4(seg,4*pad);
#if SP_RING
    if(!pointOnly){
        ep=spEndpoint(a.d,float3(0),r,j%SP_COUNT,pad);
        ep.xyz-=.0003f*a.N;
    }
#endif
    SpResult s={};
    for(uint i=0;i<c.state.w;i++){
        uint f=c.face[i],group=as_type<uint>(p[(f&0x7fffffffu)+1].w);
        if(ok&&(f>>31))continue;
        spTest(p,f,a.origin-p[group].xyz,float3(0),ep,pad,s);
        if(s.possible)return false;
    }
    return true;
}
inline float3 spDense(SourceCap a,uint j,float3 mid){
#if SP_RING
    float3 cell=spRing(j%SP_COUNT);
#if SP_COUNT<EMITTER_COUNT
    float3 t=spParent(j%SP_COUNT);
#else
    float3 t=emitterRule[j];
#endif
    float3 f=0;
    for(uint h=0;h<4;h++)for(uint k=0;k<4;k++){
        float x=mix(cell.x,cell.y,(h+.5f)*.25f),phi=atan2(t.z,t.y)+cell.z*((k+.5f)*.5f-1);
        f+=sourceBRDF(a,direction(a,float4(1,sqrt(x)*float2(cos(phi),sin(phi)),x)));
    }
    return f/16;
#else
    return mid;
#endif
}
