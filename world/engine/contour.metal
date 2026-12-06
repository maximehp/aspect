// Project onto a plane of positive depth k, looking along the light.
// Cast a horizontal ray H from the endpoint in that plane. Signed crossings
// of the oriented outline count covered layers, including holes. Closed
// surfaces contribute two crossings along occupied sightlines. An exterior
// wall, a triangulation and a folded sheet use identical algebra.
struct Outline {
    uint4 a,b;
    uint size;
};
inline uint rimBit(uint i){return i==0?0xaaaa:i==1?0xcccc:i==2?0xf0f0:0xff00;}
inline uint rimVar(thread Outline &s,uint a,uint b){
    for(uint i=0;i<min(4u,s.size);i++)if(s.a[i]==a&&s.b[i]==b)return rimBit(i);
    if(s.size>=4){s.size=5;return 0;}
    s.a[s.size]=a;s.b[s.size]=b;
    return rimBit(s.size++);
}
// Sign of ((A-O) x e) dot (Q-O), including its exact first variation
// with O, the complete spherical Q range and the mixed remainder.
inline int rimSign(float3 a,float3 e,float3 D,float3 B,float r,float pad){
    float3 w=cross(a,e);float v=dot(w,D);
    float t=dot(B,abs(cross(D-a,e)))+r*(length(w)+length(B)*length(e))+
        pad*(length(w)+(1+length(a)+length(e))*length(D));
    return v>t?1:v< -t?-1:0;
}
// 0 descend, 1 solved, 2 entirely dark. Never commit a residual unless
// every term has fit. g is the translation slot on the immutable subtree.
inline uint outlineCell(device const float4 *p,uint ptr,uint g,float3 x,float3 D,
    float3 lo,float3 hi,float3 B,float r,float pad,device DomainCell &cell,thread uint &count){
    float3 room=max(min(lo-B,D-r-hi),min(-hi-B,lo-D-r));
    uint k=room.x>=max(room.y,room.z)?0:room.y>=room.z?1:2;
    if(room[k]<=pad+.00041f)return 0;
    float3 H=0;H[(k+1)%3]=1;
    uint2 info=as_type<uint2>(p[ptr].xy);
    uint front=0;
    // An interior anchor fixes the absolute depth count. Only finite
    // silhouettes crossing the bundle can change it. Perturb generically
    // inside the source and decline numerically unresolved anchor edges.
    float3 anchor=D+r*float3(.163f,-.271f,.119f);
    int layers=0;
    for(uint j=1;j<=info.x;j++){
        uint f=as_type<uint>(p[ptr+j].x);
        float3 a=p[f].xyz,b=p[f+1].xyz,c=p[f+2].xyz;
        float3 n=cross(b-a,c-a);
        float h=dot(n,a-x);
        if(abs(h)<=dot(abs(n),B)+pad*(length(n)+length(b-a)*length(c-a)))return 0;
        if(h>0)front|=1u<<j;
#if SOURCE_METHOD!=30
        uint nV=as_type<uint>(p[f].w);
        bool away=false,near=false;
        for(uint t=0;t<nV;t++){
            float3 u=p[f+t].xyz-x,v=p[f+(t+1==nV?0:t+1)].xyz-x;
#ifdef STABLE_COEFFICIENTS
            float3 edge=cross(u,p[f+(t+1==nV?0:t+1)].xyz-p[f+t].xyz);
#else
            float3 edge=cross(u,v);
#endif
            float eps=1e-6f*length(u)*length(v)*length(anchor);
            float s=(h>0?1.f:-1.f)*dot(edge,anchor);
            away|=s< -eps;near|=abs(s)<=eps;
        }
        if(!away&&near)return 0;
        layers+=!away;
#endif
    }
    Outline vars={};int4 total[4]={};
    for(uint j=1+info.x;j<info.y;j++){
        int4 pair=as_type<int4>(p[ptr+j]);
        int2 mul=select(int2(-sign(float2(pair.zw))),int2(sign(float2(pair.zw))),
                        ((uint2(front)>>uint2(abs(pair.zw)))&1u)!=0u).xy;
        int delta=mul.x+mul.y;
        if(!delta)continue;
        float3 a=p[pair.x].xyz-x,b=p[pair.y].xyz-x;
#if SOURCE_METHOD!=30
        if(rimSign(a,b-a,D,B,r,pad))continue;
        // At a zero of the moving line equation, the endpoint is on
        // the supporting line. Opposite projected vertex signs along
        // any transverse axis certify that it lies between the vertices.
        bool inside=false,outside=false;
        for(uint t=0;t<2;t++){
            float3 U=0;U[(k+1+t)%3]=1;
            int q=rimSign(a,-U,D,B,r,pad)*rimSign(b,-U,D,B,r,pad);
            inside|=q<0;outside|=q>0;
        }
        if(outside)continue;
        if(!inside)return 0;
        uint E=rimVar(vars,pair.x,pair.y);
        if(vars.size>4)return 0;
#ifdef STABLE_COEFFICIENTS
        layers-=delta*int(dot(cross(a,p[pair.y].xyz-p[pair.x].xyz),anchor)>0);
#else
        layers-=delta*int(dot(cross(a,b),anchor)>0);
#endif
        uint up=E,down=0;
#else
        int sa=rimSign(a,-H,D,B,r,pad),sb=rimSign(b,-H,D,B,r,pad);
        if(sa&&sa==sb)continue;
        int sc=rimSign(a,b-a,D,B,r,pad);
        if((sc>0&&(sa>0||sb<0))||(sc<0&&(sa<0||sb>0)))continue;
        uint A=sa?uint(sa>0?65535:0):rimVar(vars,pair.x,0);
        uint J=sb?uint(sb>0?65535:0):rimVar(vars,pair.y,0);
        uint E=sc?uint(sc>0?65535:0):rimVar(vars,pair.x,pair.y);
        if(vars.size>4)return 0;
        uint up=(~A)&J&E,down=A&(~J)&(~E);
#endif
        for(uint t=0;t<4;t++){
            uint4 shift=4*t+uint4(0,1,2,3);
            total[t]+=delta*(int4((uint4(up)>>shift)&1u)-int4((uint4(down)>>shift)&1u));
        }
    }
    uint mask=0;
    for(uint i=0;i<16;i++)if(total[i/4][i%4]+layers>0)mask|=1u<<i;
    if(!mask)return 1;
    if(mask==65535)return 2;
    // Drop tests on which coverage no longer depends. Compress truth
    // into the low dimensions by duplicating across every unused one.
    for(int j=int(vars.size)-1;j>=0;j--){
        uint bit=1u<<j;
        if(((mask^(mask>>bit))&~rimBit(j)&65535)!=0)continue;
        uint m=0;
        for(uint i=0;i<16;i++){
            uint old=(i&(bit-1))|((i&~(bit-1))<<1);
            m|=((mask>>(old&15))&1)<<i;
        }
        mask=m;vars.size--;
        for(uint i=j;i<vars.size;i++){vars.a[i]=vars.a[i+1];vars.b[i]=vars.b[i+1];}
    }
    if(count+vars.size>10)return 0;
    uint header=0x80000000u|(k<<20)|(vars.size<<16)|mask;
    for(uint i=0;i<vars.size;i++)cell.edge[count++]=uint4(vars.a[i],g,header,vars.b[i]);
    return 1;
}
// Return 0 on uncertain numerical support or excessive expression size.
// The caller retains only complete previous terms when falling back.
inline uint outlineRead(device const float4 *p,device const uint4 *keys,float3 x,
    float3 D,float r,float pad,thread DomainMask &m){
    uint code=keys[0].z,mask=code&65535,n=(code>>16)&7;
    float3 H=0;H[(((code>>20)&3)+1)%3]=1;
    DomainMask out=m;
    uint4 bits=0;
    for(uint j=0;j<n;j++){
        uint4 key=keys[j];
        float3 a=p[key.x].xyz-x;
#ifdef STABLE_COEFFICIENTS
        float3 w=cross(a,key.w?p[key.w].xyz-p[key.x].xyz:-H);
#else
        float3 w=cross(a,key.w?p[key.w].xyz-x:-H);
#endif
        if(!(length_squared(w)>0))return 0;
        w=normalize(w);
        float d=dot(w,D);
        if(d>r+pad){bits[j]=65535;continue;}
        if(d< -r-pad)continue;
        if(out.size==4)return 0;
        if(n==1&&mask==0x5555){w=-w;mask=0xaaaa;}
        out.edge[out.size]=w;bits[j]=rimBit(out.size++);
    }
    uint truth=0;
    for(uint i=0;i<16;i++){
        uint4 v=(bits>>i)&1u;
        truth|=((mask>>(v.x+2*v.y+4*v.z+8*v.w))&1)<<i;
    }
    if(truth==65535)return 3;
    if(!truth)return 1;
    out.truth|=truth;
    // Canonicalize lone visible halfspaces for the analytic light reader.
    if(out.size==1&&out.truth==0x5555){out.truth=0xaaaa;out.edge[0]*=-1;}
    m=out;return 1;
}
