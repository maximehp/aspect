// Incremental Boolean minimization on a conservative superset of attainable
// sign words. Keep three labels while clipping one convex occluder: blocked,
// potentially newly blocked, and outside. Forget a predicate only when the
// projected labels stay disjoint. A term discarded this way cannot affect
// opacity at any feasible endpoint. Material ownership is not represented.
struct ReachBits {float3 n[5];uint k,old,add,clear;};
inline uint stripe(uint j){
    return j==0?0xaaaaaaaa:j==1?0xcccccccc:j==2?0xf0f0f0f0:j==3?0xff00ff00:0xffff0000;
}
inline uint foldWord(uint v,uint j,uint k){
    uint h=1u<<j;
    v=(v|(v>>h))&~stripe(j);
    // Swap the vacated bit with the most recently appended predicate.
    uint a=stripe(k);
    return ((v&~a)|((v&a)>>((1u<<k)-h)));
}
inline void simplify(thread ReachBits &w){
    for(int j=int(w.k)-1;j>=0;j--){
        uint a=foldWord(w.old,j,w.k-1),b=foldWord(w.add,j,w.k-1),c=foldWord(w.clear,j,w.k-1);
        if((a&b)|(b&c)|(a&c))continue;
        w.old=a;w.add=b;w.clear=c;
        --w.k;w.n[j]=w.n[w.k];
    }
}
inline float supportAt(ReachShell f,float3 D,float3 n){return dot(D,n)+shellSupport(f,n);}
inline uint reduceFace(device const float4 *p,float3 x,float3 D,float r,float pad,ReachShell f,thread DomainMask &m){
    float3 n=normalize(cross(p[1].xyz-p[0].xyz,p[2].xyz-p[0].xyz));
    float h=dot(n,p[0].xyz-x);
    if(!(abs(h)>pad))return 0;
    float s=h>0?1.f:-1.f;
    bool ordered=abs(h)>pad+.0002f&&-supportAt(f,D,-s*n)>abs(h)+pad+.0004f;
    ReachBits w={};
    w.k=m.size;
    for(uint j=0;j<w.k;j++)w.n[j]=m.edge[j];
    uint mask=(1u<<(1u<<w.k))-1;
    w.old=m.truth&mask;w.add=mask^w.old;
    uint count=as_type<uint>(p[0].w);
    for(uint j=0;j<count;j++){
        float3 a=p[j].xyz,b=p[j+1==count?0:j+1].xyz;
        float3 normal=s*cross(a-x,b-a);float size=length(normal);
        if(!(size>0))return 0;
        float3 v=normal/size;
        float margin=pad*(1+(length(a-x)+length(b-x))*length(D)/size);
        if(supportAt(f,D,v)<-margin)return 1;
        if(supportAt(f,D,-v)<-margin)continue;
        uint z=w.k,step=1u<<z,yes=~0u,no=~0u;
        for(uint i=0;i<z;i++){
            float3 u=w.n[i];uint bit=stripe(i);
            // If u+v never reaches zero, one joint sign is impossible.
            // Apply the same argument with u-v. Coincident planes keep ties.
            if(supportAt(f,D,u+v)<-margin)yes&=~bit;
            if(supportAt(f,D,-u-v)<-margin||all(u==-v))no&=bit;
            if(supportAt(f,D,v-u)<-margin||all(u==v))yes&=bit;
            if(supportAt(f,D,u-v)<-margin||all(u==v))no&=~bit;
        }
        w.old=(w.old&no)|((w.old&yes)<<step);
        w.clear=((w.clear|w.add)&no)|((w.clear&yes)<<step);
        w.add=(w.add&yes)<<step;
        if(!w.add)return 1;
        w.n[w.k++]=v;
        simplify(w);
        if(w.k>4&&j+1<count)return 0;
    }
    if(!ordered)return 0;
    w.old|=w.add;w.add=0;
    if(!w.clear)return 3;
    simplify(w);
    if(w.k>4)return 0;
    for(uint j=0;j<w.k;j++)m.edge[j]=w.n[j];
    for(uint j=w.k;j<4;j++)w.old|=w.old<<(1u<<j);
    m.size=w.k;m.truth=w.old;
    if(m.size==1&&m.truth==0x5555){m.edge[0]=-m.edge[0];m.truth=0xaaaa;}
    return 1;
}
