// One projected triangle. Its joint predicate (A-o)x(B-o) dot (e-o)
// changes sign only at edge/segment incidence. Independent launch and
// endpoint depth margins keep the crossing strictly inside the trimmed ray.
struct JointMask {
    float3 edge[3],cut[3];
    float3 moment;
    uint live,valid,full;
};
inline JointMask joMask(BeamReader g,SourceCap a,uint2 id){
    JointMask c={};if(!id.x||a.inside)return c;
    device const HitBatch &b=g.b[id.x-1];
    if(b.d.mrc.z>=0)return c;
    float3 p[3];float3 off=b.d.offset.xyz-a.origin;
    float scale=max(1.f,max(a.dist,length(off)));
    for(uint i=0;i<3;i++){
        p[i]=float3(g.v[g.ix[b.first+3*id.y+i]].p)+off;
        scale=max(scale,length(p[i]));
    }
    float3 n=cross(p[1]-p[0],p[2]-p[0]);
    float depth=dot(n,p[0]),sg=depth<0?-1.f:1.f;
    float r=sqrt(a.r2),eps=6e-6f*scale;
    float3 C=a.d-.0003f*a.N;
    float tol=eps*scale*scale;
    if(!(abs(depth)>(.0004f+eps)*length(n)+tol&&sg*dot(n,C-p[0])>(r+.0004f+eps)*length(n)+tol))return c;
    c.full=1;c.valid=1;
    for(uint i=0;i<3;i++){
        float3 h=sg*cross(p[i],p[(i+1)%3]);float z=dot(h,C),m=r*length(h);
        if(z < -m-tol){c.valid=0;c.full=0;return c;}
        c.edge[i]=h/tol;c.full&=uint(z>m+tol);
        // The linear disk is only an integration proxy. It never culls.
        float2 d=(a.dist*sqrt(2*a.cap))*float2(dot(h,a.X),dot(h,a.Y));
        float len=length(d);
        if(z>=len)continue;
        if(z<=-len||!(len>1e-19f)){c.live=4;continue;}
        if(c.live<3)c.cut[c.live++]=float3(d,z)/len;
    }
    return c;
}
inline bool joBlocks(thread const JointMask &c,float3 segment){
    return c.valid&&(c.full||(dot(c.edge[0],segment)>1&&dot(c.edge[1],segment)>1&&dot(c.edge[2],segment)>1));
}
// Green area via straight pieces and exposed circular arcs. The exact
// interval events in this proxy are tangencies, root ordering swaps,
// and crossings of the chosen angular branch. No disk subdivision.
inline float3 joIntegral(thread float3 *p,uint n){
    if(!n)return float3(1,0,0);
    if(n==1){
        float h=p[0].z,z=sqrt(max(0.f,1-h*h));
        return float3(jointArea(h),p[0].xy*(2.f/3.f*invPi*z*z*z));
    }
    float area=0;float2 first=0;
    bool anchor=true;
    for(uint i=0;i<n;i++){
        float h=p[i].z;float2 a=p[i].xy,t=float2(a.y,-a.x);
        float2 x=-h*a;float z=sqrt(max(0.f,1-h*h)),lo=-z,hi=z;
        if(abs(a.x+h)<2e-5f)return float3(-2);
        anchor&=a.x+h>0;
        for(uint j=0;j<n;j++)if(j!=i){
            float b=dot(p[j].xy,x)+p[j].z,d=dot(p[j].xy,t);
            if(abs(d)<1e-6f){
                if(abs(b)<3e-6f)return float3(-2);
                if(b<0)hi=-2;
            }else if(d>0)lo=max(lo,-b/d);
            else hi=min(hi,-b/d);
        }
        if(lo>=hi)continue;
        area+=h*(hi-lo);
        first+=a*((1-h*h)*(hi-lo)-(hi*hi*hi-lo*lo*lo)/3);
        if(lo==-z){float2 v=x+t*lo;float u=atan2(v.y,v.x);area+=u+(u<0?2*M_PI_F:0);}
        if(hi== z){float2 v=x+t*hi;float u=atan2(v.y,v.x);area-=u+(u<0?2*M_PI_F:0);}
    }
    float m=float(anchor)+area*(.5f*invPi);
    if(!(m>=-1e-4f&&m<=1.0001f)||!all(isfinite(first)))return float3(-2);
    return float3(clamp(m,0.f,1.f),first*(.5f*invPi));
}
inline float3 joMeasure(thread JointMask &c){
    if(!c.valid||c.live>3)return 0;
    return joIntegral(c.cut,c.live);
}
inline bool joInside(thread const JointMask &c,float2 uv){
    if(!c.valid||c.live>3)return false;
    for(uint i=0;i<c.live;i++)if(dot(c.cut[i],float3(uv,1))<0)return false;
    return true;
}
inline uint2 joSend(BeamReader g,uint2 id,bool take){
    uint lane=simd_min(take&&id.x?g.jointLane:32u);
    if(lane==32)return 0;
    return simd_broadcast(id,ushort(lane));
}
inline float3 joTrace(instance_acceleration_structure scene,BeamReader g,SourceCap a,float2 uv,bool rev,
                     thread JointMask &c,thread JointMask &q,thread uint2 &id){
    float3 w;float3 seg=sourceSegment(a,dot(uv,uv),uv.x*a.X+uv.y*a.Y,w);
    if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)return 0;
    float len=length(seg);
    if(len>.0006f){
        if(joBlocks(c,seg)||joBlocks(q,seg))return 0;
        float3 u=seg/len;
        ray path(rev?a.origin+seg:a.origin,rev?-u:u,rev?.0004f:.0002f,len-(rev?.0002f:.0004f));
        intersector<triangle_data,instancing> hit;
        hit.assume_geometry_type(geometry_type::triangle);hit.force_opacity(forced_opacity::opaque);
        hit.accept_any_intersection(JO_ANY!=0);
        auto z=hit.intersect(path,scene,255);
        if(z.type!=intersection_type::none){
            id=uint2(1+g.starts[z.instance_id]+z.geometry_id,z.primitive_id);return 0;
        }
    }
    return sourceBRDF(a,w);
}
inline float3 jointEdges(instance_acceleration_structure scene,BeamReader g,SourceCap a,uint light){
    uint seed=sourceHash(g.jointPixel^(0x9125a133u*(1+light))^(SOURCE_SEED*0x74a31f69u));
    uint side=(g.jointPixel^(g.jointPixel/3840))&1u;
    bool rev=JO_DIR==1||(JO_DIR==2&&((g.jointPixel>>1)&1u));
    uint2 first=0;
    JointMask none={},q={};
    float2 uv=jointUV(0,seed);
    float3 sum=joTrace(scene,g,a,uv,rev,none,q,first);
    uint2 a0=joSend(g,first,!side),a1=joSend(g,first,side);
    JointMask c=joMask(g,a,side?a0:a1);
#if JO_EXCHANGE
    q=joMask(g,a,first);
#endif
    float3 m=0,seen=0;
#if JO_FIT
    m=joMeasure(c);
    if(m.x<0){m=0;c.live=4;}
    if(joInside(c,uv))seen=float3(1,uv);
#endif
    if(!JO_FIT&&(c.full||q.full))return sum/EMITTER_COUNT;
    #pragma clang loop unroll(disable)
    for(uint j=1;j<EMITTER_COUNT;j++){
        float2 u=jointUV(j,seed);
#if JO_FIT
        if(joInside(c,u))seen+=float3(1,u);
#endif
        uint2 next=0;
        sum+=joTrace(scene,g,a,u,JO_DIR==2?(rev!=bool(j&1)):rev,c,q,next);
#if JO_EXCHANGE
        if(next.x&&j+1<EMITTER_COUNT&&j<8){
            JointMask h=joMask(g,a,next);
            if(h.valid)q=h;
            if(!JO_FIT&&q.full)break;
        }
#endif
    }
    float3 result=sum/EMITTER_COUNT;
#if JO_FIT
    if((m.x>0||seen.x>0)&&dot(a.N,a.k)>.08f){
        float3 diff=seen/EMITTER_COUNT-m;
        float2 slope=sqrt(2*a.cap)*float2(dot(a.N,a.X),dot(a.N,a.Y))/dot(a.N,a.k);
        result+=sourceBRDF(a,a.k)*(diff.x+dot(diff.yz,slope));
    }
#endif
    return result;
}
