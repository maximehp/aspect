// An approximate first-return law on one complete raster quad. No new
// per-pixel storage. See strategy/COLLECTIVE_RETURN.md for the visibility
// assumption, support failures and the ordinary rate-sharing control.
inline float4 primaryIncident(float3 p,float3 normal,float3 face,constant Frame &a,
                             depth2d_array<float> z,instance_acceleration_structure scene,BeamReader beams){
    if(a.tint.w<=0)return float4(0,0,0,1);
    float3 g=length_squared(face)>0?normalize(face):normal;
    float3 n=dot(g,normal)<0?-normal:normal;
    bool share=quad_ballot(!quad_is_helper_thread()&&length_squared(face)>0).all();
    float3 q=p,m=n,h=g;
    uint lane=0;
    float2 sign=0;
    float3 px=0,py=0,nx=0,ny=0;
    if(share){
        float3 axis=normalize(quad_sum(n));
        float3 side=normalize(quad_sum(g));
        share=quad_all(dot(axis,n)>.999f&&dot(side,g)>.999f);
#if RETURN_PATCH == 4
        // A Duff frame changes orientation at the normal equator. Avoid
        // replacing dissimilar quadratures or very long grazing footprints.
        share&=quad_all((n.z<0)==(axis.z<0)&&abs(dot(g,normalize(a.eye.xyz-p)))>.08f);
#endif
        if(share){
            lane=quad_prefix_exclusive_sum(1u);
            sign=float2(lane&1u,lane>>1)*2-1;
            q=quad_sum(p)*.25f;m=axis;h=side;
            // Half-steps along native screen axes, centred at q. Perspective
            // moves slightly off this affine parameterization.
            px=quad_sum((p-q)*sign.x)*.25f;py=quad_sum((p-q)*sign.y)*.25f;
            nx=quad_sum(n*sign.x)*.25f;ny=quad_sum(n*sign.y)*.25f;
        }
    }
    float4 total=0,du=0,dv=0;
    float3 mass=0;
    float nearest=INFINITY;
    // Unified trace loop also handles incomplete quads at full rate.
    #pragma clang loop unroll(disable)
    for(int j=int(lane);j<SURFACE_BOUNCE;j+=share?4:1){
        // Reorder the 16-site spiral by nearby azimuth before distributing
        // it over lanes. Keep every sample and its donor-sky pair together.
        int i=share&&SURFACE_BOUNCE==16?(5*j)&15:j;
        float3 w=cosineDirection(m,(float(i)+.5f)/SURFACE_BOUNCE,fract((float(i)+.5f)*.618033989f));
        if(dot(h,w)<=0)continue;
        Landing t;
        float4 value=0;
        surfaceTerm(i,q,h,w,a,z,scene,beams,value,t);
#if RETURN_PATCH == 4
        if(t.hit)nearest=min(nearest,length_squared(t.p-q));
#endif
        total+=value;
        float2 d=0;
#if RETURN_PATCH == 3
        // Reproject an infinitesimal stationary donor area. The derivative
        // includes both projected cosines and inverse square. Escape at
        // infinity only changes with the receiving normal.
        float inv=1/max(dot(m,w),1e-6f);
        d=float2(dot(nx,w),dot(ny,w))*inv;
        if(t.hit&&length_squared(t.facing)>0){
            float3 b=normalize(t.facing);
            float3 D=(4*w-m*inv-b/min(dot(b,w),-1e-6f))/max(distance(q+.0003f*h,t.p),1e-6f);
            d+=float2(dot(D,px),dot(D,py));
        }
        // Bound each affine weight away from zero at every corner. This
        // limits grazing extrapolation, but cannot recover changed support.
        d/=max(1.f,2*(abs(d.x)+abs(d.y)));
        du+=d.x*value;dv+=d.y*value;
#endif
        mass+=float3(1,d);
    }
    if(!share)return total/float(SURFACE_BOUNCE);
    total=quad_sum(total);
#if RETURN_PATCH == 4
    // A nearby donor can cross the footprint. Discard the shared answer
    // there and pay for ordinary first contact. This misses unseen blockers.
    if(quad_min(nearest)<64*quad_max(length_squared(p-q)))
        return surfaceIncident(p,normal,face,a,z,scene,beams);
#endif
#if RETURN_PATCH == 1 || RETURN_PATCH == 4
    return total/float(SURFACE_BOUNCE);
#else
    total+=sign.x*quad_sum(du)+sign.y*quad_sum(dv);
    float weight=dot(quad_sum(mass),float3(1,sign));
    // Cosine mass of the two admitted hemispheres. Normalize hits and
    // escape together. A missing escape direction can never supply sky.
    // With no admitted samples report missing support as dark.
    return weight>0?max(total,0.f)*(.5f*(1+clamp(dot(g,n),0.f,1.f))/weight):float4(0);
#endif
}
