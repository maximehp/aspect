// Finite-segment ray-space certificate. A and B are trimmed endpoints.
// Each skipped convex set supplies a plane or a line-side inequality
// on (A, B, B x A). Keep the two tightest spatial planes separately.
struct EdgeSegment {float3 a,b; bool ok;};
inline EdgeSegment edgeSegment(float3 o,float3 v){
    float L=length(v);float3 w=v/max(L,1e-12f);
    return {o+.0002f*w,o+(L-.0004f)*w,L>.0006f};
}
struct EdgeProof {
    float4 a,b,al,ah,bl,bh,cl,ch,h[2];
};
static_assert(sizeof(EdgeProof)==160,"one failed tile record");
inline float edgeMin(float3 lo,float3 hi,float3 x){
    return dot(min(lo*x,hi*x),float3(1));
}
inline bool edgeAccept(thread const EdgeProof &r,EdgeSegment s,float move=0){
    if(r.a.w!=1||!s.ok||!(move>=0))return false;
    for(uint j=0;j<2;j++)
        if(min(clearGap(r.h[j],s.a),clearGap(r.h[j],s.b))<=move)return false;
    float3 u=s.a-r.a.xyz,v=s.b-r.b.xyz;
    float lower=1+edgeMin(r.al.xyz,r.ah.xyz,u)+edgeMin(r.bl.xyz,r.bh.xyz,v)
                 +edgeMin(r.cl.xyz,r.ch.xyz,cross(v,u));
    // Translating geometry by t subtracts t at both ends. Cross(v-t,u-t)
    // differs from cross(v,u) by cross(u-v,t). Scale the tolerance for
    // longer test segments. Extra slack is empirical float protection.
    float erosion=move*(r.al.w+r.bl.w*length(u-v));
    return lower>1e-4f+erosion+r.cl.w*max(0.f,length(s.b-s.a)-r.b.w);
}
inline void edgeFold(thread EdgeProof &r,float3 a,float3 b,float3 c,float pad){
    r.al.xyz=min(r.al.xyz,a);r.ah.xyz=max(r.ah.xyz,a);
    r.bl.xyz=min(r.bl.xyz,b);r.bh.xyz=max(r.bh.xyz,b);
    r.cl.xyz=min(r.cl.xyz,c);r.ch.xyz=max(r.ch.xyz,c);
    r.al.w=max(r.al.w,length(a+b));r.bl.w=max(r.bl.w,length(c));r.cl.w=max(r.cl.w,pad);
}
inline float edgePriority(float4 p,EdgeSegment s){
    return min(64*clearGap(p,s.a),clearGap(p,s.b));
}
inline void edgeStore(thread EdgeProof &r,EdgeSegment s,float4 p){
    for(uint j=0;j<2;j++)if(all(r.h[j].xyz==p.xyz)){
        r.h[j].w=min(r.h[j].w,p.w);return;
    }
    for(uint j=0;j<2;j++)if(edgePriority(p,s)<edgePriority(r.h[j],s)){
        float4 q=r.h[j];r.h[j]=p;p=q;
    }
    edgeFold(r,p.xyz/clearGap(p,s.a),0,0,0);
    edgeFold(r,0,p.xyz/clearGap(p,s.b),0,0);
}
struct EdgeChoice {float4 plane;float3 axis;float merit;};
inline float3 edgeCorner(float3 lo,float3 hi,uint i){
    return float3(i&1?hi.x:lo.x,i&2?hi.y:lo.y,i&4?hi.z:lo.z);
}
inline void edgeOffer(thread EdgeChoice &c,float3 axis,float lo,float hi,
                      float scale,float pad){
    if(max(lo,-hi)<=pad)return;
    float signum=lo>-hi?1.f:-1.f;
    float merit=(max(lo,-hi)-pad)/scale;
    if(merit>c.merit){c.axis=signum*axis;c.merit=merit;}
}
inline EdgeChoice edgeBox(float3 lo,float3 hi,EdgeSegment s,float pad){
    EdgeChoice c={};clearBox(lo,hi,s.a,s.b,pad,c.plane);
    c.merit=max(0.f,edgePriority(c.plane,s));
    float3 p=(lo+hi)*.5f,h=(hi-lo)*.5f;
    float scale=(length(s.a-p)+length(h)+(length(s.b-p)+length(h))/64)/length(s.b-s.a);
    for(uint j=0;j<3;j++){
        float3 e=0;e[j]=1;
        float3 n=cross(e,normalize(s.b-s.a));
        float x=dot(n,s.a-p),r=dot(abs(n),h);
        edgeOffer(c,e,x-r,x+r,scale,pad);
    }
    return c;
}
inline EdgeChoice edgeFace(device const float4 *p,float3 t,EdgeSegment s,float pad){
    EdgeChoice c={};clearPolygon(p,t,s.a,s.b,pad,c.plane);
    c.merit=max(0.f,edgePriority(c.plane,s));
    uint m=as_type<uint>(p->w);
    // A separating face plane often dominates all neighboring segments.
    if(c.merit>.002f*length(s.b-s.a))return c;
    float3 d=normalize(s.b-s.a);
    for(uint i=0;i<m;i++){
        float3 e=p[i+1==m?0:i+1].xyz-p[i].xyz;
        if(length(e)<1e-12f)continue;
        e=normalize(e);
        float3 n=cross(e,d);
        float lo=INFINITY,hi=-INFINITY,scale=0;
        for(uint j=0;j<m;j++){
            float3 x=t+p[j].xyz;
            float h=dot(n,s.a-x);lo=min(lo,h);hi=max(hi,h);
            scale=max(scale,length(s.a-x)+length(s.b-x)/64);
        }
        edgeOffer(c,e,lo,hi,scale/length(s.b-s.a),pad);
    }
    if(c.merit>0)return c;
    // A grazing launch may be closest to a finite edge or vertex.
    // Only separation against every vertex is allowed.
    for(uint i=0;i<m;i++){
        float3 x=t+p[i].xyz,e=p[i+1==m?0:i+1].xyz-p[i].xyz;
        float3 nearest=s.a+clamp(dot(x-s.a,d),0.f,length(s.b-s.a))*d;
        clearSide(p,m,t,nearest-x,s.a,s.b,pad,c.plane,c.merit);
        for(uint j=0;j<2;j++){
            float3 a=(j?s.b:s.a)-x;
            clearSide(p,m,t,a-e*saturate(dot(e,a)/max(dot(e,e),1e-25f)),s.a,s.b,pad,c.plane,c.merit);
        }
    }
    return c;
}
struct EdgeCheck { bool full,rigid; uint visits,failed; };
inline EdgeProof edgeWalk(device const uint *atlas,EdgeSegment s,uint budget,
                          EdgeSegment other,bool fixedOnly,thread EdgeCheck &test){
    EdgeProof r={};
    test.full=test.rigid=other.ok;
    if(!s.ok)return r;
    r.a=float4(s.a,0);r.b=float4(s.b,length(s.b-s.a));
    r.h[0]=r.h[1]=float4(0,0,0,1e20f);
    device const float4 *b=reinterpret_cast<device const float4*>(atlas);
    uint i=atlas[3],end=atlas[7],stop=end,resume=0;
    device const float4 *p=b+2*end;
    float3 shift=0;
    while(true){
        if(i==stop){if(!resume)break;i=resume;stop=end;resume=0;shift=0;continue;}
        if(test.visits>=budget)return r;
        ++test.visits;
        float4 l=b[2*i],h=b[2*i+1];
        uint next=as_type<uint>(l.w),ptr=as_type<uint>(h.w);
        float3 lo=l.xyz+shift,hi=h.xyz+shift;
#if EDGE_TIGHT
        float pad=5e-7f*(1+max(max(length(s.a),length(s.b)),max(length(shift),max(length(lo),length(hi)))));
#else
        float pad=2e-6f*(1+length(s.a)+length(s.b)+length(shift)+length(lo)+length(hi));
#endif
        EdgeChoice c={};
        if(fixedOnly)c.merit=clearBox(lo,hi,s.a,s.b,pad,c.plane);
        else c=edgeBox(lo,hi,s,pad);
        bool box=c.merit>0;
        if(!box){
            if(ptr&0x80000000u){
                float4 t=p[ptr&0x7fffffffu];shift=t.xyz;resume=next;
                i=as_type<uint>(t.w);stop=as_type<uint>(b[2*i].w);continue;
            }
            if(!ptr||(ptr&0x40000000u)){++i;continue;}
            if(fixedOnly)c.merit=clearPolygon(p+ptr,shift,s.a,s.b,pad,c.plane)?1.f:0.f;
            else c=edgeFace(p+ptr,shift,s,pad);
            if(!(c.merit>0)){test.failed=ptr;return r;}
        }
        if(all(c.axis==0)){
            if(!(min(clearGap(c.plane,s.a),clearGap(c.plane,s.b))>0))return r;
            edgeStore(r,s,c.plane);
            bool ok=min(clearGap(c.plane,other.a),clearGap(c.plane,other.b))>0;
            test.full&=ok;test.rigid&=ok;
        }else{
            uint m=box?8u:as_type<uint>(p[ptr].w);
            float3 e=c.axis,n=cross(e,s.b-s.a);
            float guard=pad*r.b.w;
            for(uint j=0;j<m;j++){
                float3 v=box?edgeCorner(lo,hi,j):shift+p[ptr+j].xyz;
                float margin=dot(n,s.a-v)-guard;
                if(!(margin>0))return r;
                edgeFold(r,cross(e,s.b-v)/margin,cross(s.a-v,e)/margin,e/margin,pad/margin);
                test.full&=dot(cross(e,other.b-other.a),other.a-v)>max(guard,pad*length(other.b-other.a));
                test.rigid&=min(dot(n,other.a-v),dot(n,other.b-v))>guard;
            }
        }
        i=box?next:i+1;
    }
    r.a.w=1;
    return r;
}
inline EdgeProof edgeSeed(device const uint *atlas,float3 o,float3 q){
    EdgeSegment s=edgeSegment(o,q-o);
    EdgeCheck ignore={};
    return edgeWalk(atlas,s,512,s,false,ignore);
}
