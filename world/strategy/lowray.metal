// Scrambled rank-one disk coordinates. The pixel shift is shared by all
// entries in a block. Nearby pixels interleave their strata on the torus.
inline uint sourceHash(uint x){
    x^=x>>16;x*=0x85ebca6bu;x^=x>>13;x*=0xc2b2ae35u;return x^(x>>16);
}
inline float lowRand(uint x){return (float(sourceHash(x)>>9)+.5f)*0x1p-23f;}
struct LowObs {
    half4 visible,all;
#if LR_EDGE
    float4 cut;
#endif
};
#if LR_EDGE
// A shadow edge through two fixed endpoints has affine signed numerator
// dot(cross(A-p,B-p),C-p) over receiver p. Differentiate the rotating
// normalization too. The local tangent model uses the apparent disk.
inline float4 lowCut(BeamReader g,SourceCap a,uint batch,uint tri,thread float &angle){
    if(a.inside)return 0;
    device const HitBatch &b=g.b[batch];
    uint j=b.first+3*tri;
    float3 off=b.d.offset.xyz-a.origin;
    float3 x=float3(g.v[g.ix[j]].p)+off;
    float3 y=float3(g.v[g.ix[j+1]].p)+off;
    float3 z=float3(g.v[g.ix[j+2]].p)+off;
    float3 C=a.d-.0003f*a.N;
    float r=sqrt(a.r2);
    float3 f=cross(y-x,z-x);
    float sign=dot(f,x)<0?-1.f:1.f;
    // Decline edges intersecting either endpoint layer. A second
    // occluder or an internal seam still requires observed correction.
    if(sign*dot(f,x)<=.0004f*length(f)||sign*dot(f,C-x)<=r*length(f))return 0;
    float3 p[3]={x,y,z};
    float4 q=float4(0,0,0,INFINITY);
    for(uint i=0;i<3;i++){
        float3 u=p[i],d=p[(i+1)%3]-u,n=cross(u,d);
        float inv=rsqrt(max(dot(n,n),1e-32f));
        float h=sign*dot(n,C)*(inv/r);
        if(h<q.w){
            float3 grad=(sign/r)*(cross(C,d)-n)*inv-h*cross(n,d)*(inv*inv);
            q=float4(grad,h);angle=atan2(sign*dot(n,a.Y),sign*dot(n,a.X));
        }
    }
    return all(isfinite(q))?q:float4(0);
}
#endif
struct LowSum {
    float3 seen,whole;
    float live;
#if LR_EDGE
    float4 edge;
    uint batch,tri;
#endif
};
inline float3 lowDraw(SourceCap a,float2 u,thread float3 &w){
    return sourceSegment(a,u.x,sqrt(u.x)*(cospi(2*u.y)*a.X+sinpi(2*u.y)*a.Y),w);
}
inline float3 conventionalSource(instance_acceleration_structure scene,BeamReader g,bool masked,SourceCap a,uint light){
    uint salt=sourceHash(0x9e3779b9u*light+g.tick);
    uint x=g.pixel%3840,y=g.pixel/3840;
    uint2 off=uint2(x*0xc13fa9a9u+y*0x91e10da5u,y*0xc13fa9a9u-x*0x91e10da5u)+uint2(salt,sourceHash(salt));
    float2 shift=float2(off>>9)*0x1p-23f;
    LowSum v={};
    uint count=EMITTER_COUNT;
    uint taken=0;
    float minY=INFINITY,maxY=0;
    float3 pilot=0;
    // Adaptive pilots use a separate production shift. At least one
    // production observation survives a flat pilot in the honest control.
    uint pilotN=(LR_ADAPT&&EMITTER_COUNT>=4)?min(4u,uint(EMITTER_COUNT)/2):0u;
    #pragma clang loop unroll(disable)
    for(uint j=0;j<count;j++){
        if(pilotN&&j==pilotN){
            bool flat=maxY-minY<=.06f*maxY;
#if LR_EARLY
            if(flat)return v.seen/float(pilotN);
#endif
            pilot=v.seen;
            if(flat)count=pilotN+max(1u,uint(EMITTER_COUNT)/16u);
            shift=float2(lowRand(salt^g.pixel),lowRand(salt^g.pixel^0x31702a45u));
        }
        uint rank=j<pilotN?j:j-pilotN;
        uint width=j<pilotN?pilotN:count-pilotN;
        float2 t=fract(shift+float2((float(rank)+.5f)/float(width),float(rank)*.38196601125f));
        float3 w;
        float3 seg=lowDraw(a,t,w);
        float3 b=sourceBRDF(a,w);
#if LR_RIS
        // Four independently shifted strata. One selection, with the
        // inverse discrete proposal and a strictly positive floor.
        float mass=max(dot(b,float3(.2126,.7152,.0722)),1e-7f);
        float picked=mass;
        for(uint m=1;m<4;m++){
            uint h=sourceHash(salt+g.pixel*197u+m*0x9e3779b9u);
            float2 u=fract(t+float2(lowRand(h),lowRand(h+1)));
            float3 d,s=lowDraw(a,u,d),f=sourceBRDF(a,d);
            float q=max(dot(f,float3(.2126,.7152,.0722)),1e-7f);
            mass+=q;
            if(lowRand(h+3+j)*mass<q){seg=s;b=f;picked=q;}
        }
        b*=mass/(4*picked);
#endif
        taken++;
        v.whole+=b;
        float len=length(seg);
        bool clear=true;
        if(any(b>0)&&len>.0006f){
            intersector<triangle_data,instancing> inter;
            inter.assume_geometry_type(geometry_type::triangle);
            inter.force_opacity(forced_opacity::opaque);
            inter.accept_any_intersection(true);
            auto hit=inter.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255);
            if(hit.type!=intersection_type::none){
                clear=false;
#if LR_EDGE
                if(!v.batch){v.batch=1+g.starts[hit.instance_id]+hit.geometry_id;v.tri=hit.primitive_id;}
#endif
            }
        }
        float3 L=clear?b:float3(0);
        v.seen+=L;
        v.live+=float(clear);
        float lum=dot(L,float3(.2126,.7152,.0722));
        minY=min(minY,lum);maxY=max(maxY,lum);
    }
#if LR_FILTER
    device LowObs &out=reinterpret_cast<device LowObs *>(g.low)[2*g.pixel+light];
    out.visible=half4(float4(min(v.seen/float(count),65504.f),v.live/float(count)));
    out.all=half4(float4(min(v.whole/float(count),65504.f),1.f));
#if LR_EDGE
    float angle=0;out.cut=v.batch?lowCut(g,a,v.batch-1,v.tri,angle):float4(0);out.all.w=half(angle);
#endif
#endif
    return pilotN?(pilot+(v.seen-pilot)*(float(EMITTER_COUNT-pilotN)/float(count-pilotN)))/float(EMITTER_COUNT):v.seen/float(taken);
}
