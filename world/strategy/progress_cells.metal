// Stored indices are only proposals. Compile a fresh line arrangement for
// the entire current finite sphere and shifted launch box before any use.
// Even on teleport, a failed hint changes work, never supplies an answer.
struct Burial { float3 A,E,B; bool active; };
inline bool buried(thread const Burial &v,float3 l,float3 h,float pad){
    // Minimize the alternating edge form over launch and node boxes.
    // n = (A - b) x E, test n.(Y - b) > 0 for every b and Y.
    float3 y=.5f*(l+h),s=.5f*(h-l),n=cross(v.A,v.E);
    float u=dot(abs(n),s)+dot(v.B,abs(cross(y-v.A,v.E)))+
            length(v.B)*length(s)*length(v.E);
    float e=pad*(1+length(n)+length(v.E)*(length(y)+length(v.A)+length(s)+length(v.B)));
    return dot(n,y)>u+e;
}
inline uint learn(device const float4 *p,device const uint4 *recent,uint slot,
                  float3 o,float3 B,float3 D,float r,float pad,device DomainCell &cell,
                  thread Burial &v){
    uint count=0;
    uint link=as_type<uint>(p[0].x);
    uint4 seen=0;
    for(uint j=0;j<4;j++){
        uint raw=recent[0][(slot+j)&3u]&0x03ffffffu;
        if(!raw)continue;
        uint i=raw-1,ptr=as_type<uint>(p[link+i/4][i%4]);
        if(!ptr||any(seen==ptr))continue;
        seen[j]=ptr;
        uint group=as_type<uint>(p[ptr+1].w);
        float3 x=o-p[group].xyz;
        uint k=domainCompileFace(p+ptr,x,D,B,r,pad);
        if(k==2)return 12;
        if(!k)continue;
        uint4 key=uint4(ptr,group,k,0);
        if(k>=16&&!v.active){
            uint edge=k&15,end=edge+1==as_type<uint>(p[ptr].w)?0:edge+1;
            v.A=p[ptr+edge].xyz-x;
            v.E=(k<32?1.f:-1.f)*(p[ptr+end].xyz-p[ptr+edge].xyz);
            v.B=B;v.active=true;
            if(count)cell.edge[count]=cell.edge[0];
            cell.edge[0]=key;
        }else cell.edge[count]=key;
        count++;
    }
    return count;
}
