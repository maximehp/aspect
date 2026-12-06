// Select compact continuous receiver domains from current visible depth.
// Depth only places the boxes. A caller outside the stored box always
// takes ordinary hardware rays. All subsequent tests enclose the full box.
#if SOURCE_METHOD>=40
#include "occupied.metal"
#ifdef PRIMARY_LAWS
constant uint tiles=bank;
#else
constant uint tiles=bank+firstPhysical;
#endif
#else
constant uint tiles=240*135;
#endif
struct DomainCell {uint n;uint3 reserved;uint4 edge[10];
// policy begin
#if POLICY_TILE
    uint4 proposal;
#endif
// policy end
};
kernel void domainBounds(constant Frame &a [[buffer(0)]],device float4 *b [[buffer(1)]],
                         depth2d<float,access::read> depth [[texture(0)]],
                         uint tid [[threadgroup_position_in_grid]],uint lane [[thread_index_in_threadgroup]]){
#if SOURCE_METHOD>=40
    if(tid>=firstPhysical){if(!lane)placeCell(b,tid);return;}
#endif
    uint2 corner=uint2(tid%240,tid/240)*16;
    float3 low=INFINITY,high=-INFINITY;
    for(uint j=lane;j<256;j+=32){
        uint2 i=corner+uint2(j%16,j/16);
        float z=depth.read(i);
        if(z<=0)continue;
        float2 q=(float2(i)+.5f)*float2(2.f/3840,-2.f/2160)+float2(-1,1);
        float3 p=a.eye.xyz+(a.forward.xyz+q.x*a.right.xyz+q.y*a.up.xyz)*(NEAR_Z/z);
        low=min(low,p);high=max(high,p);
    }
    float3 l=simd_min(low),h=simd_max(high);
    if(!lane){
        uint i=as_type<uint>(b[0].x)+2*tid;
        bool valid=l.x<=h.x;
        b[i]=float4(valid?(l+h)*.5f:float3(0),valid);
        b[i+1]=float4(valid?(h-l)*.5f+.00045f:float3(0),0);
    }
}
// The signed aperture edge at an arbitrary origin O is (A-O) x E.
// At reference X, dot(edge,C-X) varies over X+B by the linear term
// dot(B,(C-A) x E). Expand the sphere term by r |B| |E|. This rejects
// surfaces and redundant inequalities for all consumers of the law.
inline uint domainCompileFace(device const float4 *p,float3 x,float3 D,float3 B,float r,float pad){
    float3 a=p[0].xyz-x,b=p[1].xyz-x,n=cross(b-a,p[2].xyz-x-a);
    float h=dot(n,a),s=h<0?-1.f:1.f,L=length(n);
    float near=abs(h)-dot(abs(n),B),far=s*dot(n,D-a);
    if(!(near>pad*L))return 1;
    if(far<-(r+pad)*L)return 0;
    bool ordered=near>(pad+.0002f)*L&&far>(r+pad+.0004f)*L;
    uint first=0,num=0,count=as_type<uint>(p[0].w);
    for(uint i=0;i<count;i++){
        b=p[i+1==count?0:i+1].xyz-x;
        float3 e=b-a,w=s*cross(a,e);
        float v=dot(w,D);
        float bound=dot(B,abs(cross(D-a,e)))+r*(length(w)+length(B)*length(e))
            +pad*(length(w)+(length(a)+length(b)+length(B))*length(D));
        if(v < -bound)return 0;
        if(v<=bound){first=i;num++;}
        a=b;
    }
    if(ordered&&!num)return 2;
    if(ordered&&num==1)return (s>0?16u:32u)+first;
    return 1;
}
#ifdef CONTOUR
#include "contour.metal"
#endif
#ifdef PERSISTENT_LAWS
#include "persistent.metal"
#endif
kernel void domainCells(constant Frame &a [[buffer(0)]],device float4 *b [[buffer(1)]],
                        uint2 tid [[thread_position_in_grid]]){
    uint top=as_type<uint>(b[0].w),end=as_type<uint>(b[1].w),base=as_type<uint>(b[0].x);
    device const float4 *p=b+2*end;
    device DomainCell &cell=reinterpret_cast<device DomainCell*>(b+base+2*tiles)[tid.y*tiles+tid.x];
    float4 box=b[base+2*tid.x];float3 o=box.xyz,B=b[base+2*tid.x+1].xyz;
    if(box.w==0){cell.n=11;cell.reserved=0;return;}
#ifdef PERSISTENT_LAWS
    persistentCell(b,p,tid,o,B,a.light[tid.y].xyz,a.lampOptions[tid.y].w,cell);
    return;
#endif
    float3 D=a.light[tid.y].xyz-o;
    float r=a.lampOptions[tid.y].w,pad=2e-6f*(1+length(o)+length(D)+length(B));
    float3 x=o,l=D-r-pad,h=D+r+pad;
    uint resume=0,stop=end,i=top,visited=0,group=0,count=0;
#if SOURCE_METHOD>=40
    if(stillValid(b,tid,box,B,l,h,pad))return;
#endif
    cell.n=11;
    bool incomplete=false;
    while(true){
        if(i==stop){if(!resume)break;i=resume;stop=end;resume=0;x=o;continue;}
#if SOURCE_METHOD==43
        // A remote edit can change the visited ancestors even if neither
        // old nor new root enters this bundle. Keep the local work budget
        // independent of those visits. At most 2*groups-1 extra nodes.
        if(i<top&&++visited>640){incomplete=true;break;}
#else
        if(++visited>640){incomplete=true;break;}
#endif
        float4 low=b[2*i],high=b[2*i+1];
        uint next=as_type<uint>(low.w),ptr=as_type<uint>(high.w);
        if(!domainBox(low.xyz-x-B-pad,high.xyz-x+B+pad,l,h)){i=next;continue;}
        if(ptr&0x80000000u){
            group=ptr&0x7fffffffu;
            float4 shift=p[group];x=o-shift.xyz;
            resume=next;i=as_type<uint>(shift.w);stop=as_type<uint>(b[2*i].w);continue;
        }
#ifdef CONTOUR
        if(ptr&0x40000000u){
            uint state=outlineCell(p,ptr&0x3fffffffu,group,x,D,low.xyz-x,high.xyz-x,B,r,pad,cell,count);
            if(state==2){cell.n=12;return;}
            if(state==1){i=next;continue;}
            ++i;continue;
        }
#endif
        if(ptr){
            uint k=domainCompileFace(p+ptr,x,D,B,r,pad);
            if(k==2){cell.n=12;return;}
            if(k){
                if(count==10){
#if SOURCE_METHOD>=24 && SOURCE_METHOD<30
                    // Further leaves can still bury the entire aperture.
                    // Keep the first ten for one-sided exclusion meanwhile.
                    incomplete=true;continue;
#else
                    cell.n=13;return;
#endif
                }
                cell.edge[count++]=uint4(ptr,group,k,0);
            }
        }
        ++i;
    }
    cell.n=count+(incomplete?16:0);
}
inline uint domainRead(BeamReader g,uint light,float3 o,float3 D,float r,thread DomainMask &m){
    if(!g.domainId)return 0;
    device const float4 *b=reinterpret_cast<device const float4 *>(g.atlas);
    uint base=as_type<uint>(b[0].x),i=g.domainId-1;
    float3 X=b[base+2*i].xyz,B=b[base+2*i+1].xyz;
    if(any(abs(o-X)>B))return 0;
    device const DomainCell &cell=reinterpret_cast<device const DomainCell*>(b+base+2*tiles)[light*tiles+i];
    uint n=cell.n;
    if(n==12)return 3;
// policy begin
#if defined(OPTICAL_POLICY) && OPTICAL_POLICY!=4 && !defined(POLICY_WALK)
    bool retained=g.primaryClear&&n==13;
    if(retained)n=10;
#endif
// policy end
    if(n==11||n==13)return 0;
    bool incomplete=n>=16;n&=15;
#if SOURCE_METHOD==23 || SOURCE_METHOD>=30
// policy begin
#if defined(OPTICAL_POLICY) && OPTICAL_POLICY!=4 && !defined(POLICY_WALK)
    if(!g.primaryClear)
#endif
// policy end
    if(incomplete)return 0;
#endif
    device const float4 *p=b+2*as_type<uint>(b[1].w);
    bool failed=incomplete;
// policy begin
#if defined(OPTICAL_POLICY) && OPTICAL_POLICY!=4 && !defined(POLICY_WALK)
    failed|=retained;
#endif
// policy end
    float pad=2e-6f*(1+length(o)+length(D));
    for(uint j=0;j<n;j++){
        uint4 key=cell.edge[j];
        float3 x=o-p[key.y].xyz;
#ifdef CONTOUR
        if(key.z&0x80000000u){
            uint state=outlineRead(p,cell.edge+j,x,D,r,pad,m);
            if(state==3)return 3;
            if(!state)failed=true;
            j+=((key.z>>16)&7)-1;
            continue;
        }
#endif
        if(key.z==1){
            uint state=domainFace(p+key.x,x,D,r,pad,m);
            if(state==3)return 3;
            if(!state)failed=true;
        }else{
            uint i=key.z&15,next=i+1==as_type<uint>(p[key.x].w)?0:i+1;
#ifdef STABLE_COEFFICIENTS
            float3 a=p[key.x+i].xyz-x,e=p[key.x+next].xyz-p[key.x+i].xyz;
            float3 w=normalize(cross(a,e)*(key.z>=32?-1.f:1.f));
#else
            float3 a=p[key.x+i].xyz-x,b1=p[key.x+next].xyz-x;
            float3 w=normalize(cross(a,b1)*(key.z>=32?-1.f:1.f));
#endif
            float d=dot(w,D);
            if(d>r+pad)return 3;
            if(d< -r-pad)continue;
            if(m.size>=4){failed=true;continue;}
            if(m.size==1){
                float3 u=m.edge[0];
                if(dot(D,u+w)>r*length(u+w)+pad)return 3;
                float t=dot(D,u-w);
                if(abs(t)>r*length(u-w)+pad){if(t<0)m.edge[0]=w;continue;}
            }
            m.truth|=m.size==0?0xaaaa:m.size==1?0xcccc:m.size==2?0xf0f0:0xff00;
            m.edge[m.size++]=w;
        }
    }
    return failed?0:m.size?2:1;
}
