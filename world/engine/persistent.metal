// Local laws belong to one opaque translation group. They enclose a box
// of launches and a ball of endpoints in that group's own coordinates.
// Other groups are discovered afresh. No cached failure can hide a ray.
struct LocalLaw {float4 centre,extent,lamp; DomainCell program;};

// Common-depth interval test interpolates widths B -> r instead of paying
// the full receiver width at the lamp. Also test a transverse separating
// plane against the actual sphere support. Neither step samples its centre
// as a substitute for the source.
inline bool meetsBundle(float3 lo,float3 hi,float3 B,float3 D,float r,float pad){
    if(!domainBox(lo-B-pad,hi+B+pad,D-r+B,D+r-B))return false;
    float3 c=(lo+hi)*.5f;
    float3 n=c-D*clamp(dot(c,D)/max(1e-25f,dot(D,D)),0.f,1.f);
    float h=max(dot(abs(n),B),dot(n,D)+r*length(n));
    return dot(n,c)-dot(abs(n),(hi-lo)*.5f)<=h+pad*(1+length(n));
}
// Append exactly one group's current law. A failure is an instruction
// to trace the full complement in hardware. A certified dark group wins
// independently of all other groups.
inline uint gatherGroup(device const float4 *b,device const float4 *p,uint group,
    float3 x,float3 B,float3 D,float r,device DomainCell &out,uint count,bool cheap){
    float pad=4e-6f*(1+length(x)+length(D)+length(B)+r);
    uint i=as_type<uint>(p[group].w),end=as_type<uint>(b[2*i].w),visits=0;
    while(i<end){
        if(++visits>640)return 11;
        float4 lo=b[2*i],hi=b[2*i+1];
        uint next=as_type<uint>(lo.w),ptr=as_type<uint>(hi.w);
        float3 l=lo.xyz-x,h=hi.xyz-x;
        if(!meetsBundle(l,h,B,D,r,pad)){i=next;continue;}
        if(ptr&0x40000000u){
            if(cheap){++i;continue;}
            uint state=outlineCell(p,ptr&0x3fffffffu,group,x,D,l,h,B,r,pad,out,count);
            if(state==2)return 12;
            i=state==1?next:i+1;continue;
        }
        if(ptr){
            uint k=domainCompileFace(p+ptr,x,D,B,r,pad);
            if(k==2)return 12;
            if(k){
                if(count==10)return 13;
                out.edge[count++]=uint4(ptr,group,k,0);
            }
        }
        ++i;
    }
    return count;
}
// Event reduction on unions of independent moving halfspaces. The
// oriented edge function is affine in O for fixed Q. A sign change in
// f_i-f_j is required for their blocked sets to exchange dominance.
// A positive lower bound on f_i+f_j proves that no gap survives.
struct EventSide {float3 n,e,c;};
inline EventSide eventSide(device const float4 *p,uint4 key,float3 o,float3 D){
    uint i=key.x,j=key.w;
    float s=1;
    if(key.z&0x80000000u)s=(key.z&65535)==0xaaaa?1:-1;
    else{
        uint k=key.z&15;j=i+(k+1)%as_type<uint>(p[i].w);i+=k;
        if(key.z>=32)s=-1;
    }
    float3 a=p[i].xyz-(o-p[key.y].xyz),e=p[j].xyz-p[i].xyz;
    float3 n=cross(a,e);s/=max(1e-20f,length(n));
    return {n*s,e*s,cross(D-a,e)*s};
}
inline float eventMargin(float3 n,float3 e,float3 c,float3 B,float r,float pad){
    return dot(abs(c),B)+r*(length(n)+length(B)*length(e))+pad*(1+length(c)+r*length(e));
}
inline void orderEvents(device DomainCell &cell,device const float4 *p,float3 o,float3 B,float3 D,float r){
    uint count=cell.n;
    if(!count||count>10)return;
    // A union may also include unsolved launch faces and coupled masks.
    // Never delete one operand of a coupled clause. Keep auxiliary chart
    // edges (w==0, no physical second vertex) in the ordinary reader.
    uint candidates=0;
    for(uint i=0;i<count;i++){
        uint z=cell.edge[i].z;
        if(z!=1&&(!(z&0x80000000u)||(((z>>16)&7)==1&&cell.edge[i].w!=0)))
            candidates|=1u<<i;
    }
    if(!candidates)return;
    float pad=1e-5f*(1+length(o)+length(B)+length(D)+r);
    uint remove=0;
    for(uint i=0;i<count;i++){
        if(!(candidates&(1u<<i)))continue;
        uint4 key=cell.edge[i];EventSide a=eventSide(p,key,o,D);
        float t=dot(a.n,D),bound=eventMargin(a.n,a.e,a.c,B,r,pad);
        cell.reserved.y|=1;
        if(t>bound){cell.n=12;cell.reserved.y|=2;return;}
        if(t< -bound){cell.reserved.y|=4;remove|=1u<<i;continue;}
        for(uint j=0;j<i;j++){
            if(!(candidates&~remove&(1u<<j)))continue;
            EventSide q=eventSide(p,cell.edge[j],o,D);
            cell.reserved.y|=8;
            if(dot(a.n+q.n,D)>eventMargin(a.n+q.n,a.e+q.e,a.c+q.c,B,r,pad)){
                cell.n=12;cell.reserved.y|=16;return;
            }
            float3 n=a.n-q.n;
            float v=dot(n,D),b=eventMargin(n,a.e-q.e,a.c-q.c,B,r,pad);
            if(abs(v)>b)cell.reserved.y|=32;
            if(v< -b){remove|=1u<<i;break;}
            if(v>b)remove|=1u<<j;
        }
    }
    if(!remove)return;
    uint kept=0;
    for(uint i=0;i<count;i++)if(!(remove&(1u<<i)))cell.edge[kept++]=cell.edge[i];
    cell.n=kept;
}
inline bool containsLaw(device const LocalLaw &law,float3 x,float3 B,float3 lamp,float r){
    if(law.centre.w==0)return false;
    float pad=2e-6f*(1+length(x)+length(lamp)+length(B)+r);
    return all(abs(x-law.centre.xyz)+B+pad<=law.extent.xyz)&&
        length(lamp-law.lamp.xyz)+r+pad<=law.lamp.w;
}
inline void copyLaw(device DomainCell &dst,device const DomainCell &src){
    dst.n=src.n;
    if(src.n<=10)for(uint i=0;i<src.n;i++)dst.edge[i]=src.edge[i];
}
inline void persistentCell(device float4 *b,device const float4 *p,uint2 tid,
    float3 o,float3 B,float3 lamp,float r,device DomainCell &cell){
    uint group=as_type<uint>(p[0].y),top=as_type<uint>(b[0].w),end=as_type<uint>(b[1].w);
    float3 D=lamp-o,x=o-p[group].xyz,C=lamp-p[group].xyz;
    cell.reserved=0;
#if SOURCE_METHOD==44
    cell.n=gatherGroup(b,p,group,x,B,D,r,cell,0,false);
#else
    uint base=as_type<uint>(p[0].x);
    uint flip=as_type<uint>(p[0].z);
    device LocalLaw *pool=reinterpret_cast<device LocalLaw*>(b+base);
    device LocalLaw *old=pool+(2*tid.y+1-flip)*tiles;
    device LocalLaw &dst=pool[(2*tid.y+flip)*tiles+tid.x];
    uint found=tiles,guess=tid.x;
    device const float4 *camera=p+as_type<uint>(p[0].w);
    float3 q=x-camera[0].xyz;
    float z=dot(camera[3].xyz,q);
    if(z!=0){
        float2 uv=float2(dot(camera[1].xyz,q),-dot(camera[2].xyz,q))/z;
        if(all(abs(uv)<1)){
            uint2 c=uint2((uv+1)*float2(120,67.5f));
            if(c.x<240&&c.y<135)guess=c.x+240*c.y;
        }
    }
    if(containsLaw(old[tid.x],x,B,C,r))found=tid.x;
    int offsets[5]={0,-1,1,-240,240};
    for(uint j=0;found==tiles&&j<5;j++){
        uint id=guess+offsets[j];
        if(id<tiles&&containsLaw(old[id],x,B,C,r)){found=id;break;}
    }
    if(found<tiles){
        dst.centre=old[found].centre;dst.extent=old[found].extent;dst.lamp=old[found].lamp;
        copyLaw(dst.program,old[found].program);
        cell.reserved.x=found==tid.x?1:2;
    }else{
        // A wider envelope trades proof reach for longer lifetime. The
        // actual expression is always bound at the current receiver.
        float3 E=B+max(B*.8f,float3(.015f*r));
        float R=r*1.45f;
        dst.centre=float4(x,1);dst.extent=float4(E,0);dst.lamp=float4(C,R);
        // The fast schedule first tries a cheap envelope of ordinary
        // convex patches. It spends the contour budget only on demand.
        dst.program.n=gatherGroup(b,p,group,x,E,D,R,dst.program,0,SOURCE_METHOD==46);
    }
    copyLaw(cell,dst.program);
    cell.reserved.z=cell.n+1;
    if(cell.n==11||cell.n==13){
        // A broad failure says nothing about the narrow domain. Try to
        // recover its positive support, including the full contour walk.
        cell.n=gatherGroup(b,p,group,x,B,D,r,cell,0,false);
    }
#endif
    if(cell.n>10)return;
    // A new entrant can come from any other motion group, including one
    // which had no previous contact with either receiver or emitter.
    float pad=4e-6f*(1+length(o)+length(D)+length(B)+r);
    for(uint i=top;i<end;){
        float4 lo=b[2*i],hi=b[2*i+1];uint ptr=as_type<uint>(hi.w);
        if(!meetsBundle(lo.xyz-o,hi.xyz-o,B,D,r,pad)){i=as_type<uint>(lo.w);continue;}
        ++i;if(!(ptr&0x80000000u))continue;
        uint g=ptr&0x7fffffffu;if(g==group)continue;
        cell.n=gatherGroup(b,p,g,o-p[g].xyz,B,D,r,cell,cell.n,false);
        if(cell.n>10)return;
    }
    orderEvents(cell,p,o,B,D,r);
}
