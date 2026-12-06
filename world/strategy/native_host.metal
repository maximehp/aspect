// Independent host. Only the marked section imports Aspect visibility.
#include <metal_stdlib>
#include <metal_raytracing>
using namespace metal;
using namespace raytracing;
// FRAME
struct VertexData {packed_float3 p,n;packed_float2 uv;};
struct Projected {float4 clip [[position]];float3 n;float2 uv;};
vertex Projected projectMesh(uint i [[vertex_id]],device const VertexData *v [[buffer(0)]],
                             constant Frame &a [[buffer(1)]],constant Surface &s [[buffer(2)]]){
    float3 q=float3(v[i].p)+s.offset.xyz-a.eye.xyz;
    float3 x=a.right.xyz,y=a.up.xyz,z=a.forward.xyz;
    float3 p=float3(dot(q,cross(y,z)),dot(q,cross(z,x)),dot(q,cross(x,y)))/dot(x,cross(y,z));
    return {float4(p.xy,NEAR_Z,p.z),float3(v[i].n),float2(v[i].uv)};
}
struct Layers {half4 surface [[color(0)]],normalRough [[color(1)]],emission [[color(2)]];};
fragment Layers deferred(Projected p [[stage_in]],constant Surface &s [[buffer(0)]],
        texture2d<float> base [[texture(0)]],texture2d<float> mr [[texture(1)]],texture2d<float> em [[texture(2)]]){
    constexpr sampler tex(coord::normalized,address::repeat,filter::linear,mip_filter::linear);
    float2 m=mr.sample(tex,p.uv).bg*s.finish.xy;
    return {half4(float4(base.sample(tex,p.uv).rgb*s.base.rgb,m.x)),
            half4(float4(normalize(p.n),m.y)),half4(float4(em.sample(tex,p.uv).rgb*s.emission.rgb,s.offset.w))};
}
inline float3 point(constant Frame &a,uint2 xy,float z){
    float2 p=(float2(xy)+.5f)*float2(2.f/3840,-2.f/2160)+float2(-1,1);
    return a.eye.xyz+(a.forward.xyz+a.right.xyz*p.x+a.up.xyz*p.y)*(NEAR_Z/z);
}
inline float3 facing(float3 n,float3 v){return normalize(dot(n,v)<0?-n:n);}
inline uint mix32(uint x){x^=x>>16;x*=0x7feb352du;x^=x>>15;x*=0x846ca68bu;return x^(x>>16);}
inline float sampleUnit(uint i){return (float(i>>9)+.5f)*0x1p-23f;}
inline uint page(uint tile,uint lamp){return 2*(lamp*32400+tile);}
inline void add(device atomic_uint *stats,uint k,uint count=1){
#if AUDIT
    if(count)atomic_fetch_add_explicit(stats+k,count,memory_order_relaxed);
#endif
}
#if MODE
struct BeamReader {device const uint *atlas;uint domainId;};
// ASPECT VISIBILITY
#endif
#if MODE>=2
static_assert(sizeof(ClearCert)==112,"host transfer layout");
// A locally retained positive keeps its original active volume. Every
// group that moved since its discovery must still miss the entire new
// reader hull, including on a later frame in which that group is still.
inline bool excludeMoved(constant Frame &a,device const uint *atlas,uint tile,float3 centre,float radius,
                         thread ClearCert &c){
    device const float4 *b=reinterpret_cast<device const float4*>(atlas);
    uint base=as_type<uint>(b[0].x)+2*tile;
    float3 x=b[base].xyz,B=b[base+1].xyz,D=centre-x;
    float guard=2e-5f*(1+length(x)+length(B)+length(D)+radius);
    c.info.w=(c.info.w&0x7fffffffu)|a.changed;
    uint mask=c.info.w;
    while(mask){
        uint h=2*a.rootNode[ctz(mask)];
        float3 lo=b[h].xyz-x-B-guard,hi=b[h+1].xyz-x+B+guard;
        if(domainBox(lo,hi,D-radius-guard,D+radius+guard))return false;
        mask&=mask-1;
    }
    return true;
}
kernel void discover(constant Frame &a [[buffer(0)]],device const uint *atlas [[buffer(1)]],
                     device ClearCert *current [[buffer(2)]],device const ClearCert *prior [[buffer(3)]],device atomic_uint *stats [[buffer(4)]],
                     depth2d<float,access::read> depth [[texture(0)]],texture2d<float,access::read> normals [[texture(2)]],
                     uint3 i [[thread_position_in_grid]]){
    uint slot=page(i.x,i.y)+i.z;
    ClearCert c={};
    uint2 xy=16*uint2(i.x%240,i.x/240)+(i.z?uint2(11,10):uint2(4,5));
    float z=depth.read(xy);
    if(z>0){
        float3 p=point(a,xy,z),n=facing(normals.read(xy).xyz,a.eye.xyz-p),o=p+.0003f*n;
        float3 D=a.light[i.y].xyz-o;float r=a.lampOptions[i.y].w;
        DomainMask m={};
        if(length(D)>r&&dot(D,n)+r>0&&!domainRead({atlas,i.x+1},i.y,o,D,r,m)){
            float3 k=normalize(D);
            float3 u=normalize(cross(k,abs(k.z)<.8f?float3(0,0,1):float3(1,0,0)));
            float3 end=a.light[i.y].xyz+r*((i.z?.55f:-.55f)*u-sqrt(1-.55f*.55f)*k);
            bool reuse=false;
            if(a.history){
                c=prior[slot];
                float drift=a.displacement;
                if(drift>0)drift+=2e-6f*(1+length(o)+length(end));
                if(MODE>=4&&a.rootCount<=31&&c.info.x==1){
                    reuse=clearAccept(c,o,end,0)&&excludeMoved(a,atlas,i.x,a.light[i.y].xyz,r,c);
                }else if(clearAccept(c,o,end,drift)){
                    // Erode the whole description. This charges motion over
                    // the complete chain of retained generations.
                    c.start.w-=drift;c.end.w-=drift;
                    for(uint h=0;h<4;h++)c.plane[h].w-=drift;
                    reuse=true;
                }else if(c.info.x==3){
                    device const float4 *base=reinterpret_cast<device const float4*>(atlas);
                    device const float4 *f=base+2*as_type<uint>(base[1].w);
                    DomainMask test={};
                    reuse=domainFace(f+c.info.y,o-f[c.info.z].xyz,end-o,0,
                                     2e-6f*(1+length(o)+length(end-o)),test)==3;
                }
                if(reuse){add(stats,42+c.info.x);c.info.w|=0x80000000u;}
                else add(stats,46);
            }
            if(!reuse)c=clearTrace(atlas,o,end,MODE>=7?1536:384);
            add(stats,32+c.info.x);
            if(!reuse){add(stats,36,c.info.w);c.info.w=0;}
            if(c.info.x==1&&c.info.y)add(stats,37);
        }
    }
    current[slot]=c;
}
// Bind a positive envelope once for the actual receiver. A translated
// negative witness is only an identity. Recompute all physical tests.
struct Positive {float4 end;float4 plane[4];uint all;uint previous;};
inline bool bindClear(thread const ClearCert &c,float3 o,float3 C,float r,float motion,
                      uint previous,thread Positive &q){
    if(c.info.x!=1||length(o-c.start.xyz)+motion>=c.start.w)return false;
    float d=length(C-c.end.xyz);
    q.end=float4(c.end.xyz,c.end.w-motion);
    if(d>=q.end.w+r)return false;
    q.all=d+r<q.end.w;q.previous=previous;
    for(uint i=0;i<4;i++){
        float4 p=c.plane[i];p.w-=motion;
        float h=clearGap(p,C),span=r*length(p.xyz);
        if(clearGap(p,o)<=0||h+span<=0)return false;
        q.all&=uint(h>span);q.plane[i]=p;
    }
    return true;
}
inline bool covered(thread const Positive &q,float3 endpoint){
    if(q.all)return true;
    if(length(endpoint-q.end.xyz)>=q.end.w)return false;
    for(uint i=0;i<4;i++)if(clearGap(q.plane[i],endpoint)<=0)return false;
    return true;
}
#endif
inline bool blocked(instance_acceleration_structure scene,float3 o,float3 v){
    float l=length(v);if(l<=.0006f)return false;
    intersector<triangle_data,instancing> hit;
    hit.assume_geometry_type(geometry_type::triangle);hit.accept_any_intersection(true);
    return hit.intersect(ray(o,v/l,.0002f,l-.0004f),scene,255).type!=intersection_type::none;
}
#if MODE<0
// Contact from an already required query. Identity is unordered. It is
// used only to locate a possible blocker, never as a nearest material.
// Rebind the immutable welded polygon at the current actual launch.
// A complete block needs depth containment across the entire sphere.
inline bool learnBlock(instance_acceleration_structure scene,float3 o,float3 seg,float3 D,float r,
                       device const uint *atlas,device const float4 *groups,uint groupCount,
                       thread DomainMask &m,thread uint &shape,thread uint &hits,device atomic_uint *stats,bool record){
    float l=length(seg);if(l<=.0006f)return false;
    intersector<triangle_data,instancing> hit;
    hit.assume_geometry_type(geometry_type::triangle);hit.accept_any_intersection(true);
    auto h=hit.intersect(ray(o,seg/l,.0002f,l-.0004f),scene,255);
    if(record)add(stats,49);
    if(h.type==intersection_type::none)return false;
    hits++;if(record)add(stats,50);
    float4 group=groups[h.instance_id];
    device const uint *first=reinterpret_cast<device const uint*>(groups+groupCount);
    uint tri=first[uint(group.w)+h.geometry_id]+h.primitive_id;
    device const float4 *b=reinterpret_cast<device const float4*>(atlas);
    device const float4 *p=b+2*as_type<uint>(b[1].w);
    uint links=as_type<uint>(p[0].x),key=as_type<uint>(p[links+tri/4][tri%4]);
    if(!key)return true;
    uint size=m.size;
    uint result=domainFace(p+key,o-group.xyz,D,r,8e-6f*(1+length(o-group.xyz)+length(o)+length(D)),m);
    if(result==3){shape=3;if(record)add(stats,51);}
    else if(m.size>size&&record)add(stats,52);
    return true;
}
#endif
// Isotropic GGX with height-correlated Smith masking and Schlick Fresnel.
// Host controls the two-sided diffuse term and preserves texture variation.
inline float3 response(float3 n,float3 V,float3 w,float3 diffuse,float3 f0,float a2,float nv,float gv){
    float l=saturate(dot(n,w));if(l<=0)return 0;
    float3 h=normalize(V+w);
    float nh=saturate(dot(n,h)),p=1-saturate(dot(V,h)),t=p*p;
    float3 F=f0+(1-f0)*(t*t*p);
    float den=(1-nh*nh)+a2*nh*nh;
    float gl=sqrt(a2+(1-a2)*l*l);
    float spec=.5f*a2/(den*den*max(1e-7f,l*gv+nv*gl));
    return (l/M_PI_F)*((1-F)*diffuse+F*spec);
}
#if AUDIT
inline void saveSite(device float4 *out,device atomic_uint *stats,float3 o,float3 v,uint code,uint pixel){
    uint i=atomic_fetch_add_explicit(stats+63,1u,memory_order_relaxed);
    if(i<524288){out[2*i]=float4(o,float(code));out[2*i+1]=float4(v,float(pixel));}
}
#endif
kernel void illuminate(constant Frame &a [[buffer(0)]],device const uint *atlas [[buffer(1)]],
#if MODE>=2
                       device const ClearCert *current [[buffer(2)]],
#endif
                       device atomic_uint *stats [[buffer(4)]],instance_acceleration_structure scene [[buffer(5)]],
#if AUDIT
                       device uint4 *past [[buffer(6)]],device float4 *examples [[buffer(7)]],
#endif
#if MODE<0
                       device const float4 *groups [[buffer(8)]],
#endif
                       depth2d<float,access::read> depth [[texture(0)]],
                       texture2d<float,access::read> colour [[texture(1)]],texture2d<float,access::read> normal [[texture(2)]],
                       texture2d<float,access::read> emission [[texture(3)]],texture2d<float,access::write> result [[texture(4)]],
                       uint2 xy [[thread_position_in_grid]]){
    float z=depth.read(xy);
#if AUDIT
    device atomic_uint *globalStats=stats;
    uint px=xy.x+3840*xy.y;
    bool inspect=AUDIT==2||(px%128==mix32(px/128)%128);
    if(AUDIT==2)stats+=64*(xy.x/16+240*(xy.y/16));
    uint4 before[2]={};
    if(AUDIT==1&&inspect)for(uint j=0;j<2;j++){before[j]=past[(px/128)*2+j];past[(px/128)*2+j]=0;}
#endif
    if(z<=0){result.write(float4(0,0,0,1),xy);return;}
    float4 b=colour.read(xy),nr=normal.read(xy),e=emission.read(xy);
    float3 p=point(a,xy,z),V=normalize(a.eye.xyz-p),n=facing(nr.xyz,V);
    float3 o=p+.0003f*n,base=b.xyz*a.tint.xyz,diffuse=(1-b.w)*base,f0=mix(float3(.04f),base,b.w);
    float rough=clamp(nr.w,.045f,1.f),a2=rough*rough*rough*rough;
    float nv=max(1e-5f,dot(n,V)),gv=sqrt(a2+(1-a2)*nv*nv);
    float3 L=e.xyz;
    uint tile=xy.x/16+240*(xy.y/16),pixel=xy.x+3840*xy.y;
#if AUDIT
    if(inspect){add(stats,40);add(stats,41,e.w>0);}
#endif
    for(uint j=0;j<2;j++){
        float3 C=a.light[j].xyz,D=C-o;
        float r=a.lampOptions[j].w,d=length(D);
        if(dot(n,D)+r<=0||d<1e-9f)continue;
        bool outside=d>r;
        float3 k=D/d,U=normalize(cross(k,abs(k.z)<.8f?float3(0,0,1):float3(1,0,0))),T=cross(k,U);
        float rho=r/d,cap=outside?rho*rho/(1+sqrt(max(0.f,1-rho*rho))):2.f;
        float3 energy=a.lampOptions[j].xyz*(2*cap/(r*r*SITES));
        uint seed=mix32(pixel+0x9e3779b9u*j);
        float phase=sampleUnit(seed),radial=sampleUnit(mix32(seed));
        float3 sum=0;
#if AUDIT
        uint counts[10]={};uint lit=0,answeredLit=0,falseOpen=0,falseDark=0,newLit=0,newBlock=0;
        uint2 bits=0,valid=0;float3 thinSeg[2];uint thinCode[2];bool entrantSaved=false;
        uint4 old=inspect?before[j]:uint4(0);
#endif
#if MODE
        DomainMask m={};uint shape=outside?domainRead({atlas,tile+1},j,o,D,r,m):0;
#endif
#if MODE>=2
        uint dark=0,previousDark=0,positive=0;
        Positive q={};
#if MODE==12
        // Share a single signed mask. Running out of edges here only
        // declines the new witness. domainFace commits size/truth on success.
        thread DomainMask &witness=m;
#else
        DomainMask witness={},exception={};
#endif
        if(!shape&&outside){
            device const float4 *b0=reinterpret_cast<device const float4*>(atlas);
            device const float4 *faces=b0+2*as_type<uint>(b0[1].w);
            // Keep at most one positive component. A miss only costs coverage.
            for(uint h=0;h<2;h++){
                ClearCert c=current[page(tile,j)+h];
                bool oldSeed=bool(c.info.w&0x80000000u);
                if(MODE!=11&&(c.info.x==3||(MODE==10&&c.info.x==1&&c.info.y))){
                    float3 x=o-faces[c.info.z].xyz;
                    uint size=witness.size;
                    uint v=domainFace(faces+c.info.y,x,D,r,2e-6f*(1+length(o)+d),witness);
                    if(oldSeed&&(v==3||size!=witness.size))previousDark=1;
                    if(v==3){dark=3;break;}
                }else if(MODE!=10&&!positive&&c.info.x==1){
                    if(c.info.w&0x7fffffffu){
                        uint base=as_type<uint>(b0[0].x)+2*tile;
                        if(any(abs(o-b0[base].xyz)>b0[base+1].xyz))continue;
                    }
                    if(bindClear(c,o,C,r+1e-5f*(1+d+r),2e-6f*(1+length(o)+d+r),uint(oldSeed),q)){
#if MODE==12
                        thread DomainMask &residual=m;
#else
                        DomainMask residual={};
#endif
                        if(c.info.y){
                            // This support excluded one face. Rebind it in
                            // CURRENT geometry, even if the rest is reusable.
                            float3 x=o-faces[c.info.z].xyz;
                            uint answer=domainFace(faces+c.info.y,x,D,r,2e-6f*(1+length(o)+d),residual);
                            if(answer==3){if(MODE==11)continue;dark=3;previousDark=oldSeed;break;}
                            if(!answer)continue;
                        }
#if MODE!=12
                        exception=residual;
#endif
                        positive=1;
                    }
                }
            }
        }
#endif
#if MODE<0
        uint hits=0;bool record=false;
#if AUDIT
        record=inspect;
        DomainMask original=m;uint initial=shape;
#endif
#endif
        uint count=SITES;
#if MODE&&!AUDIT
        if(shape==3)count=0;
#endif
#if MODE>=2&&!AUDIT
        if(dark==3)count=0;
#endif
        // Supplemental fixed prefix. After two nominal slots the remaining
        // loop needs no identity, mutable mask or compiler-table reads.
        #pragma clang loop unroll(full)
        for(uint pass=0;pass<(MODE==-2?2u:1u);pass++){
        uint limit=(MODE==-2&&pass==0)?min(count,2u):count;
        #pragma clang loop unroll(disable)
        for(uint step=pass?2u:0u;step<limit;step++){
            uint i=step;
#if COHERENT
            // Keep the same directions, including the random rotation.
            // Permute by the nearest azimuth bin to align adjacent lanes.
            uint shift=32-ctz(uint(SITES));
            uint angle=((reverse_bits(step)>>shift)+SITES-uint(phase*SITES))&(SITES-1u);
            i=reverse_bits(angle)>>shift;
#endif
            // Independently scrambled Hammersley sites in solid angle.
            float t=cap*((float(i)+radial)/SITES),cosTheta=1-t,sinTheta=sqrt(max(0.f,t*(2-t)));
            float phi=2*M_PI_F*fract(phase+float(reverse_bits(i))*0x1p-32f);
            float3 w=k*cosTheta+sinTheta*(U*cos(phi)+T*sin(phi));
            if(dot(n,w)<=0)continue;
            float h=sqrt(max(0.f,r*r-d*d*t*(2-t)));
            float3 seg=w*(d*cosTheta+(outside?-h:h));
            uint decision=0,source=0;
#if MODE==12
            // The attribution of a merged partial mask is deliberately
            // mixed. Compare net resolved count against unmodified 36.
            uint v=dark==3?3:sampleSupport(shape?shape:2,m,seg);
            if(v==3){decision=3;source=shape?2:(previousDark?4:3);}
            else if(v&&shape){decision=1;source=1;}
            else if(v&&positive&&length(seg-D)<=r+1e-5f*(1+d+r)&&covered(q,o+seg)){decision=1;source=q.previous?6:5;}
#elif MODE
            decision=sampleSupport(shape,m,seg);
            if(decision)source=decision==3?2:1;
#endif
#if MODE>=2&&MODE!=12
            if(!decision){
                if(MODE!=11&&(dark==3||sampleSupport(0,witness,seg)==3||sampleSupport(0,exception,seg)==3)){decision=3;source=previousDark?4:3;}
                else if(positive&&sampleSupport(2,exception,seg)==2&&length(seg-D)<=r+1e-5f*(1+d+r)&&covered(q,o+seg)){decision=1;source=q.previous?6:5;}
            }
#endif
#if MODE<0
            bool visible;
            if(decision)visible=decision!=3;
            else if((MODE==-2?pass==0:hits<2)&&outside){
                visible=!learnBlock(scene,o,seg,D,r,atlas,groups,a.rootCount,m,shape,hits,stats,record);
                if(!AUDIT&&shape==3){count=0;limit=0;}
            }else visible=!blocked(scene,o,seg);
#if AUDIT
            if(inspect){
                uint baseDecision=sampleSupport(initial,original,seg);
                if(decision==3&&!baseDecision)source=3;
                if(!decision&&baseDecision)add(stats,53);
            }
#endif
#else
            bool visible=decision?decision!=3:!blocked(scene,o,seg);
#endif
#if AUDIT
            if(inspect){
                bool actual=decision?!blocked(scene,o,seg):visible;
                uint code=source+16u*actual+128u*visible;
                if(actual&&lit<2){thinSeg[lit]=seg;thinCode[lit]=code;}
                if((AUDIT==1&&i==mix32(seed^17u)%SITES)||actual!=visible)saveSite(examples,globalStats,o,seg,code,pixel);
                if(!actual&&(old[i/32]&(1u<<(i%32)))){
                    intersector<triangle_data,instancing> closest;
                    closest.assume_geometry_type(geometry_type::triangle);
                    auto h=closest.intersect(ray(o,normalize(seg),.0002f,length(seg)-.0004f),scene,255);
                    if(h.type!=intersection_type::none&&h.instance_id==a.phase){
                        add(stats,47);
                        if(!entrantSaved&&e.w==0){saveSite(examples,stats,o,seg,code|64u,pixel);entrantSaved=true;}
                    }
                }
                ++counts[source];lit+=actual;answeredLit+=actual&&decision;
                falseOpen+=visible&&!actual;falseDark+=!visible&&actual;
                uint bit=1u<<(i%32),b0=i/32;
                valid[b0]|=bit;if(actual)bits[b0]|=bit;
                if(old[2+b0]&bit){newLit+=actual&&!(old[b0]&bit);newBlock+=!actual&&(old[b0]&bit);}
            }
#endif
            if(visible)sum+=response(n,V,w,diffuse,f0,a2,nv,gv);
        }
        }
#if AUDIT
        if(inspect){
            if(AUDIT==1)past[(pixel/128)*2+j]=uint4(bits,valid);
            for(uint i=0;i<7;i++)add(stats,i,counts[i]);
            add(stats,7,falseOpen);add(stats,8,falseDark);add(stats,9,lit);
            if(lit&&lit*32<=SITES){add(stats,10);add(stats,11,lit);add(stats,12,answeredLit);
                if(AUDIT==1)for(uint h=0;h<min(2u,lit);h++)saveSite(examples,stats,o,thinSeg[h],thinCode[h]|32u,pixel);
            }
            add(stats,13,newLit);add(stats,14,newBlock);
        }
#endif
        L+=sum*energy;
    }
    float3 q=pow(max(0.f,L)*1.65f,float3(1.24f));
    result.write(float4(pow(q/(q+.74f),float3(1/2.2f)),1),xy);
}
