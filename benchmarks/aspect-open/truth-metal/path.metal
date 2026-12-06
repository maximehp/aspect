#include <metal_stdlib>
using namespace metal;

// Threaded binary tree. Interior skip is exclusive, leaves carry sheet index.
struct Node { float4 low, high; };
struct Hit { int id; float t; };
struct Params { uint count, lamps, nodes, seed, side, start, batch, depth; };
uint mix32(uint x) {
    x ^= x>>16; x *= 0x7feb352du; x ^= x>>15; x *= 0x846ca68bu;
    return x^(x>>16);
}
// Counter keyed separately for sample, pixel and replicate. Philox2x32-10.
struct Rng {
    uint pixel, sampleID, key, dim;
    float next() {
        uint a=pixel, b=sampleID, k=key+dim++*0x85ebca6bu;
        for(int i=0;i<10;i++){
            uint hi=mulhi(a,0xd256d193u);
            b ^= hi^k; k+=0x9e3779b9u;
            uint lo=a*0xd256d193u; a=b; b=lo;
        }
        return (float(a>>9)+.5f)*0x1p-23f;
    }
};
// Permute square strata independently per physical draw at the first
// interaction. Each masked operation is invertible on the enclosing
// power-of-two range. Cycle walking restricts the permutation to [0,N).
float2 square(thread Rng &r,uint side,uint salt,bool stratify){
    float2 u;
    u.x=r.next();u.y=r.next();
    if(!stratify)return u;
    uint n=side*side,mask=0xffffffffu >> clz(max(n-1,1u));
    uint key=mix32(r.pixel^mix32(r.key+salt));
    uint x=r.sampleID;
    do {
        x=(x+key)&mask;
        x^=x>>4;x=(x*0x7feb352du)&mask;
        x^=x>>2;x=(x^(key>>16))&mask;
        x=(x*0x846ca68bu)&mask;x^=x>>3;
    }while(x>=n);
    // Random rotation of the permuted ranks preserves strata and gives each
    // fixed eye stratum the full marginal, including non-power-of-two N.
    uint shift=mulhi(mix32(r.pixel+mix32(salt^r.key^0xa341316cu)),n);
    x=(x+shift)%n;
    return (float2(x%side,x/side)+u)/float(side);
}
float h(int i,int j){
    uint x=uint(i)*1597334677u ^ uint(j)*3812015801u;
    x=(x^(x>>16))*2246822519u;
    return float(x^(x>>13))*0x1p-32f;
}
float value(float x,float y){
    int i=int(floor(x)),j=int(floor(y));
    float2 t=fract(float2(x,y)); t=t*t*(3-2*t);
    return mix(mix(h(i,j),h(i+1,j),t.x),mix(h(i,j+1),h(i+1,j+1),t.x),t.y);
}
float3 paint(device const float4 *s,float3 p) {
    int k=int(s[0].w);
    float x=p[k==0?1:0]+.31f*p[k], y=p[k==2?1:2]-.17f*p[k];
    float g=value(3*x,3*y);
    float m=.84f+.14f*g+.08f*value(23*x,23*y)+.06f*value(63*x,63*y);
    if(s[2].w>0){
        float v=(y+.117f)/.54f,u=(x+.23f)/1.08f+.5f*float(int(floor(v))&1);
        float d=min(1.08f*abs(u-round(u)),.54f*abs(v-round(v)));
        m*=(.84f+.17f*h(int(floor(u)),int(floor(v)))+.08f*value(5*x,58*y+4*g))
           *(.48f+.52f*min(1.f,d/.012f));
    }
    return min(.99f,m*s[2].xyz);
}
float3 polar(float3 n,float c,float sine,float phi){
    float3 a=normalize(cross(n,abs(n.z)<.8f?float3(0,0,1):float3(1,0,0)));
    return normalize(c*n+sine*(cos(phi)*a+sin(phi)*cross(n,a)));
}
Hit nearest(float3 p,float3 d,int from,bool shadow,float4 sphere,
            device const Node *tree,uint size,device const float4 *sheets){
    Hit best={-2,shadow?1.f:1e30f};
    if(from!=-1){
        float3 q=sphere.xyz-p;
        float t=dot(q,d)/dot(d,d);
        float3 perp=fma(-t,d,q);
        float disc=(sphere.w*sphere.w-dot(perp,perp))/dot(d,d);
        if(disc>=0){
            float r=sqrt(disc),x=t-r;
            if(x<=1e-9f)x=t+r;
            if(x>1e-9f&&x<best.t){best={-1,x};if(shadow)return best;}
        }
    }
    float3 inv=1.f/select(d,float3(1e-30f),d==0);
    for(uint i=0;i<size;){
        Node b=tree[i++];
        float3 a=(b.low.xyz-p)*inv,c=(b.high.xyz-p)*inv;
        float3 l=min(a,c),u=max(a,c);
        if(max(max(l.x,l.y),max(l.z,0.f))>min(min(u.x,u.y),min(u.z,best.t))){
            i=uint(b.high.w);continue;
        }
        int id=int(b.low.w);
        if(id<0||id==from)continue;
        device const float4 *s=sheets+3*id;
        int k=int(s[0].w),j=k==0?1:0,m=k==2?1:2;
        if(d[k]==0)continue;
        float t=(s[0][k]-p[k])*inv[k];
        if(t<=1e-9f||t>best.t||(t==best.t&&id>=best.id))continue;
        float3 q=fma(t,d,p);
        if(q[j]>=s[0][j]&&q[j]<=s[1][j]&&q[m]>=s[0][m]&&q[m]<=s[1][m]){
            best={id,t};if(shadow)return best;
        }
    }
    return best;
}
kernel void render(constant Params &a [[buffer(0)]],device const float4 *scene [[buffer(1)]],
 device const Node *tree [[buffer(2)]],device const uint *pixels [[buffer(3)]],
 device float4 *out [[buffer(4)]],uint i [[thread_position_in_grid]]) {
    if(i>=a.count)return;
    uint pix=pixels[i];
    device const float4 *lights=scene+6,*sheets=lights+2*a.lamps;
    float4 sphere=scene[4];
    float3 total=0,tail=0,deep=0;
    for(uint sample=a.start;sample<a.start+a.batch;++sample){
        Rng r={pix,sample,mix32(a.seed),0};
        float x=(float(int(pix%3840)-1920)+(sample%a.side+r.next())/a.side)/1920.f;
        float y=(float(1080-int(pix/3840))-(sample/a.side+r.next())/a.side)/1080.f;
        float3 p=scene[0].xyz,d=normalize(scene[1].xyz+x*scene[2].xyz+y*scene[3].xyz),w=1;
        int from=-2;
        bool delta=false;
        for(uint depth=0;depth<=a.depth;depth++){
            Hit hit=nearest(p,d,from,false,sphere,tree,a.nodes,sheets);
            if(delta&&d.y>0)for(uint j=0;j<a.lamps;j++){
                float4 l=lights[2*j],e=lights[2*j+1];
                float t=(l.y-p.y)/d.y;
                if(t>1e-9f&&t<hit.t&&all(abs(fma(t,d,p).xz-l.xz)<=float2(l.w,e.w))){
                    float3 c=w*e.xyz; total+=c;if(depth>8)tail+=c;if(depth>16)deep+=c;
                }
            }
            // Production guard is a failure, never an accepted truncated sample.
            // Short explicit limits are available to match CPU controls.
            if(depth==a.depth&&a.depth>=256){total=float3(NAN);break;}
            if(hit.id==-2||depth==a.depth)break;
            from=hit.id;p=fma(hit.t,d,p);
            float3 n=0;
            if(from==-1){
                n=normalize(p-sphere.xyz);
                float mu=-dot(n,d);
                float2 u=square(r,a.side,1,depth==0);
                float h=u.x*.00051195631f;
                float3 l=polar(normalize(reflect(d,n)),1-h,sqrt(h*(2-h)),2*M_PI_F*u.y);
                float v=dot(n,l);if(v<=0||mu<=0)break;
                float f=1-dot(l,normalize(l-d)),f2=f*f;
                w*=mix(scene[5].xyz,float3(1),f2*f2*f)*min(1.f,v/mu);
                d=l;delta=true;
            }else{
                device const float4 *s=sheets+3*from;
                int k=int(s[0].w);p[k]=s[0][k];n[k]=d[k]>0?-1:1;
                delta=s[2].w<0;
                if(delta){
                    float mu=abs(d[k]),e=1.333f*1.333f,b=sqrt(e-1+mu*mu);
                    float2 t=float2(mu,e*mu),f=(t-b)/(t+b);
                    w*=.5f*dot(f,f);d[k]=-d[k];
                }else{
                    w*=paint(s,p);
                    for(uint j=0;j<a.lamps;j++){
                        float4 l=lights[2*j],e=lights[2*j+1];
                        float3 v=l.xyz-p;
                        float2 uv=square(r,a.side,3+j,depth==0);
                        v.x+=(2*uv.x-1)*l.w;v.z+=(2*uv.y-1)*e.w;
                        float cosR=dot(n,v),rr=dot(v,v);
                        if(v.y<=0||cosR<=0)continue;
                        if(nearest(p,v,from,true,sphere,tree,a.nodes,sheets).id==-2){
                            float3 c=w*e.xyz*(4*l.w*e.w*cosR*v.y/(M_PI_F*rr*rr));
                            total+=c;if(depth>=8)tail+=c;if(depth>=16)deep+=c;
                        }
                    }
                    float2 u=square(r,a.side,2,depth==0);float z=sqrt(u.x);d=polar(n,z,sqrt(1-u.x),2*M_PI_F*u.y);
                }
            }
            if(depth>=2){
                float survive=clamp(sqrt(max(w.x,max(w.y,w.z))),.25f,.95f);
                if(r.next()>=survive)break;
                w/=survive;
            }
        }
    }
    out[3*i]=float4(total,0);out[3*i+1]=float4(tail,0);out[3*i+2]=float4(deep,0);
}
