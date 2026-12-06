// Add the analytic unshifted once-clipped projected moment. Subtract
// its exact azimuthal mean on each nominal sampled latitude. The signed
// remainder includes displacement, material variation and all unknown
// occlusion. No positive or negative residual is clipped here.
inline float3 learnedIntegral(instance_acceleration_structure scene,BeamReader g,SourceCap a,
                              uint light,float3 edge){
    float3 pole=apertureMoment(a.k,sqrt(a.r2)/a.dist,1-a.cap,-edge);
    float predicted=.5f*(2-a.cap)*dot(a.N,pole);
    float3 gain=sourceBRDF(a,a.k)/dot(a.N,a.k);
    float nx=dot(edge,a.X),ny=dot(edge,a.Y);
    float l=sqrt(nx*nx+ny*ny);
    float3 x=l>0?(-nx*a.X-ny*a.Y)/l:a.X,y=cross(a.k,x);
    float axial=-dot(edge,a.k),shift=dot(edge,.0003f*a.N);
    float3 sum=0;
    float model=0;
    uint lead=0,strength=0;
    constexpr uint count=32;
    #pragma clang loop unroll(disable)
    for(uint j=0;j<count;j++){
        float q=a.cap*(j+.5f)/count,z=1-q,s=sqrt(q*(2-q));
        float t=a.dist*z-sqrt(max(0.f,a.r2-a.d2*s*s));
        float span=l*s,h=axial*z;
        // Ring mean on the unshifted proxy half-space, normalized by
        // the entire ring length, including its zero response.
        if(h>=span)model+=z*dot(a.N,a.k);
        else if(h> -span){
            float v=clamp(-h/span,-1.f,1.f);
            model+=invPi*(acos(v)*z*dot(a.N,a.k)+sqrt(1-v*v)*s*dot(a.N,x));
        }
        h+=shift/t;
        if(h<=-span)continue;
        float halfArc=h>=span?M_PI_F:acos(clamp(-h/span,-1.f,1.f));
        float phi=(2*fract((j+.5f)*.61803398875f)-1)*halfArc;
        float3 w=z*a.k+s*(cos(phi)*x+sin(phi)*y);
        float3 seg=t*w-.0003f*a.N;
        float len=length(seg);
        if(len>.0006f){
            intersector<triangle_data,instancing> cast;
            cast.assume_geometry_type(geometry_type::triangle);
            cast.force_opacity(forced_opacity::opaque);cast.accept_any_intersection(true);
            auto h0=cast.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255);
            if(h0.type!=intersection_type::none){
                uint batch=g.starts[h0.instance_id]+h0.geometry_id;
                voteContact(g.b[batch].first/3+h0.primitive_id+1,lead,strength);
                continue;
            }
        }
        sum+=halfArc*invPi*sourceBRDF(a,w);
    }
    publishContact(g,light,lead,strength);
    return sum/count+gain*(predicted-model/count);
}
