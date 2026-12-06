// When the tile overflows, finish only surviving relationships at the
// exact launch. Cap the retry independently of angular accuracy.
inline uint reachPoint(BeamReader g,float3 o,float3 D,float r,thread DomainMask &m){
    device const float4 *b=reinterpret_cast<device const float4 *>(g.atlas);
    uint top=as_type<uint>(b[0].w),end=as_type<uint>(b[1].w);
    device const float4 *p=b+2*end;
    float pad=2e-6f*(1+length(o)+length(D));
    ReachShell f=shellAt(D,0,r,pad);
    float3 x=o;
    uint resume=0,stop=end,i=top,visited=0;
    while(true){
        if(i==stop){if(!resume)break;i=resume;stop=end;resume=0;x=o;continue;}
        if(++visited>384)return 0;
        float4 low=b[2*i],high=b[2*i+1];
        uint next=as_type<uint>(low.w),ptr=as_type<uint>(high.w);
        if(!shellNode(low.xyz-x,high.xyz-x,0,D,r,pad,f)){i=next;continue;}
        if(ptr&0x80000000u){
            float4 shift=p[ptr&0x7fffffffu];x=o-shift.xyz;
            resume=next;i=as_type<uint>(shift.w);stop=as_type<uint>(b[2*i].w);continue;
        }
        if(ptr&&!(ptr&0x40000000u)){
            device const float4 *z=p+ptr;
            float3 n=normalize(cross(z[1].xyz-z[0].xyz,z[2].xyz-z[0].xyz));
            float h=dot(n,z[0].xyz-x);
            // The shadow segment starts at a positive fraction, and stops
            // before the first spherical contact. Contract both endpoints.
            float lo=.0002f/(length(D)+r),hi=1-.0004f/(length(D)+r);
            float a=dot(n,D),l=a-shellSupport(f,-n),u=a+shellSupport(f,n);
            if(min(lo*l,hi*l)>h+pad||max(lo*u,hi*u)<h-pad){++i;continue;}
            uint state=domainFace(z,x,D,r,pad,m);
            if(state==3)return 3;
            if(!state)return 0;
        }
        ++i;
    }
    return m.size?2:1;
}
