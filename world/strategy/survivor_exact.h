// Shared C++/Metal filter for *rejecting* one impossible opaque triangle.
// Only words that admit exact common integer coordinates are eligible.
// Treat all undecided and unsupported cases as possible hits.
struct SX96 { uint x,y,z; };
struct SX3 { int x,y,z; };
inline SX96 sxPlus(SX96 a,SX96 b){
    uint x=a.x+b.x,t=a.y+b.y,y=t+uint(x<a.x);
    return SX96{x,y,a.z+b.z+uint(t<a.y)+uint(y<t)};
}
inline SX96 sxNeg(SX96 a){return sxPlus(SX96{~a.x,~a.y,~a.z},SX96{1,0,0});}
inline uint sxHigh(uint x,uint y){
    uint a=x&65535u,b=x>>16,c=y&65535u,d=y>>16;
    uint t=b*c+((a*c)>>16);
    return b*d+(t>>16)+(((t&65535u)+a*d)>>16);
}
inline uint sxAbs(int x){return uint(x<0?-x:x);}
inline SX96 sxProduct(int a,int b,int c){
    uint x=sxAbs(a),y=sxAbs(b),z=sxAbs(c),l=x*y,h=sxHigh(x,y);
    uint t=sxHigh(l,z),m=t+h*z;
    SX96 r={l*z,m,sxHigh(h,z)+uint(m<t)};
    return ((a<0)!=(b<0))!=(c<0)?sxNeg(r):r;
}
inline int sxDet(SX3 a,SX3 b,SX3 c){
    SX96 p=sxPlus(sxProduct(a.x,b.y,c.z),sxPlus(sxProduct(a.y,b.z,c.x),sxProduct(a.z,b.x,c.y)));
    SX96 n=sxPlus(sxProduct(a.x,b.z,c.y),sxPlus(sxProduct(a.y,b.x,c.z),sxProduct(a.z,b.y,c.x)));
    SX96 r=sxPlus(p,sxNeg(n));
    return r.z>>31?-1:int((r.x|r.y|r.z)!=0u);
}
inline SX3 sxDelta(SX3 a,SX3 b){return SX3{a.x-b.x,a.y-b.y,a.z-b.z};}
struct SXPoint {uint x,y,z;};
struct SXWords {SXPoint a,b,c,t,o,w;};
inline SXPoint sxMax(SXPoint a,SXPoint b){
    return SXPoint{a.x>b.x?a.x:b.x,a.y>b.y?a.y:b.y,a.z>b.z?a.z:b.z};
}
inline SXPoint sxSize(SXPoint a){
    return SXPoint{(a.x>>23)&255u,(a.y>>23)&255u,(a.z>>23)&255u};
}
// The largest significand is shifted left by four bits. Smaller terms
// may use an exact right shift. Never silently round tiny components.
inline int sxInt(uint v,uint e){
    if((v&0x7fffffffu)==0)return 0;
    uint h=(v>>23)&255u,m=0x800000u|(v&0x7fffffu);
    if(!h||e==255u)return 0x40000000;
    if(e<=h+4u)m<<=h+4u-e;
    else{
        uint n=e-h-4u;
        if(n>=24u||(m&((1u<<n)-1u)))return 0x40000000;
        m>>=n;
    }
    return v>>31?-int(m):int(m);
}
inline SX3 sxExpand(SXPoint a,SXPoint e){return SX3{sxInt(a.x,e.x),sxInt(a.y,e.y),sxInt(a.z,e.z)};}
inline bool sxBad(SX3 a){return a.x==0x40000000||a.y==0x40000000||a.z==0x40000000;}
inline int sxExclude(SXWords v,bool depth){
    SXPoint e=sxMax(sxMax(sxSize(v.a),sxSize(v.b)),sxMax(sxSize(v.c),sxSize(v.t)));
    e=sxMax(e,sxMax(sxSize(v.o),sxSize(v.w)));
    SX3 a=sxExpand(v.a,e),b=sxExpand(v.b,e),c=sxExpand(v.c,e);
    SX3 t=sxExpand(v.t,e),o=sxExpand(v.o,e),w=sxExpand(v.w,e);
    if(sxBad(a)||sxBad(b)||sxBad(c)||sxBad(t)||sxBad(o)||sxBad(w))return 0;
    o=sxDelta(o,t);
    a=sxDelta(a,o);b=sxDelta(b,o);c=sxDelta(c,o);
    // |word| < 2^28. Translated components and edge differences
    // are below 2^30. Six signed products fit within signed 96 bits.
    int x=sxDet(a,b,w),y=sxDet(b,c,w),z=sxDet(c,a,w);
    if(x*y<0||y*z<0||z*x<0)return 1;
    if(depth){
        SX3 u=sxDelta(b,a),h=sxDelta(c,a);
        if(sxDet(u,h,a)*sxDet(u,h,w)<0)return 2;
    }
    return 0;
}
