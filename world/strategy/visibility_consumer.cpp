// Standalone verification reader. C++17, little-endian float32 packets.
// No World, Metal, scene material, camera projection or host API dependency.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using Clock=chrono::steady_clock;
double ms(Clock::time_point s){return chrono::duration<double,milli>(Clock::now()-s).count();}
struct V {double x,y,z;double operator[](int i)const{return i?i==1?y:z:x;}};
V operator+(V a,V b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
V operator-(V a,V b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
V operator*(V a,double t){return {a.x*t,a.y*t,a.z*t};}
V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
double len(V a){return sqrt(dot(a,a));}
V norm(V a){return a*(1/len(a));}
struct F {float x,y,z;operator V()const{return {x,y,z};}};
struct Law {
    F o;float r;F d;uint32_t shape;
    struct {F n;uint32_t pad;} edge[4];
    uint32_t size,truth,unknown,full,overflow,onward,light,key;
};
static_assert(sizeof(Law)==128);
struct Triangle {F a,b,c;};
static_assert(sizeof(Triangle)==36);
template<class T> vector<T> load(const char* file){
    ifstream in(file,ios::binary|ios::ate);
    auto n=in.tellg();assert(n>0&&size_t(n)%sizeof(T)==0);
    vector<T> out(size_t(n)/sizeof(T));in.seekg(0);in.read((char*)out.data(),n);assert(in);
    return out;
}
struct Ray {V o,d;double l;};
struct Box {
    V a={INFINITY,INFINITY,INFINITY},b=a*(-1);
    void grow(V v){
        a={min(a.x,v.x),min(a.y,v.y),min(a.z,v.z)};
        b={max(b.x,v.x),max(b.y,v.y),max(b.z,v.z)};
    }
    bool possible(Ray r,double hi)const{
        double lo=.0002;
        for(int i=0;i<3;i++){
            double x=a[i]-r.o[i],y=b[i]-r.o[i],s=r.d[i];
            if(!s){if(x>0||y<0)return false;continue;}
            if(s<0)swap(x,y);
            lo=max(lo,x/s);hi=min(hi,y/s);if(lo>hi)return false;
        }
        return true;
    }
};
struct Hit {int id=-1,n=0;double t=INFINITY;};
struct Node {Box box;int l=0,r=0,start,end,axis=0;};
struct Tree {
    const vector<Triangle>& tris;
    vector<int> ids;
    vector<Node> nodes;
    explicit Tree(const vector<Triangle>& t):tris(t),ids(t.size()){
        iota(ids.begin(),ids.end(),0);build(0,int(ids.size()));
    }
    int build(int start,int end){
        Node n;n.start=start;n.end=end;
        int i=nodes.size();nodes.push_back(n);
        auto center=[&](int j){auto t=tris[j];return V(t.a)+t.b+t.c;};
        Box bounds;
        for(int j=start;j<end;j++){
            auto t=tris[ids[j]];n.box.grow(t.a);n.box.grow(t.b);n.box.grow(t.c);
            bounds.grow(center(ids[j]));
        }
        if(end-start>6){
            auto size=bounds.b-bounds.a;
            for(int k=1;k<3;k++)if(size[k]>size[n.axis])n.axis=k;
            int mid=(start+end)/2;
            nth_element(ids.begin()+start,ids.begin()+mid,ids.begin()+end,
                [&](int a,int b){return center(a)[n.axis]<center(b)[n.axis];});
            n.l=build(start,mid);n.r=build(mid,end);
        }
        nodes[i]=n;return i;
    }
    // mode 0 any blocker, 1 closest deterministic owner, 2 count all.
    template<int mode> bool query(Ray ray,Hit &h,int i=0)const{
        auto& n=nodes[i];double hi=ray.l-.0004;
        if(!n.box.possible(ray,mode==1?min(h.t,hi):hi))return false;
        if(n.l){
            bool flip=ray.d[n.axis]<0;
            bool hit=query<mode>(ray,h,flip?n.r:n.l);
            if(!mode&&hit)return true;
            return query<mode>(ray,h,flip?n.l:n.r)||hit;
        }
        bool hit=false;
        for(int j=n.start;j<n.end;j++){
            int id=ids[j];auto& t=tris[id];
            V a=t.a,u=V(t.b)-a,v=V(t.c)-a,p=cross(ray.d,v),s=ray.o-a;
            double det=dot(u,p);if(!det)continue;
            double x=dot(s,p)/det;if(x<0||x>1)continue;
            V q=cross(s,u);double y=dot(ray.d,q)/det;if(y<0||x+y>1)continue;
            double d=dot(v,q)/det;if(d<.0002||d>hi)continue;
            ++h.n;hit=true;
            if(d<h.t||(d==h.t&&id<h.id)){h.t=d;h.id=id;}
            if(!mode)return true;
        }
        return hit;
    }
};
enum Decision {Unknown,Clear,Blocked};
unsigned sector(V v){
    unsigned s=4*((v.x<0)+2*(v.y<0)+4*(v.z<0));
    double x=abs(v.x),y=abs(v.y),z=abs(v.z);
    return s+(x>y+z?0:y>z+x?1:z>x+y?2:3);
}
// Host supplies the launch, sphere, snapshot and opacity contract token.
// An exact match is required. Unknown always invokes ordinary geometry.
Decision answer(const Law& a,V v,bool same=true,bool sectors=true){
    if(!same||a.onward||len(v)<=.0006)return Unknown;
    V w=v-a.d;
    double tol=1e-5*(1+len(V(a.d))+a.r);
    if(abs(len(w)-a.r)>tol)return Unknown;
    // Reject far-cap endpoints and deliberately stay away from silhouette.
    if(dot(w,v)>=-1e-9*len(v)*a.r)return Unknown;
    // This stronger near-side test also implies the shell reader guard.
    assert(len(w)>0&&dot(w,a.d)<=(.0003+tol-a.r)*len(w));
    if(a.shape==3)return Blocked;
    if(a.shape==1)return Clear;
    unsigned bits=0;
    for(unsigned j=0;j<a.size;j++){
        double h=dot(a.edge[j].n,v);
        if(abs(h)<=2e-6*len(v))return Unknown;
        if(h>=0)bits|=1u<<j;
    }
    if(a.size&&(a.truth>>bits&1))return Blocked;
    if(a.shape==2)return Clear;
    if(!a.overflow||!sectors)return Unknown;
    // A tiny sector tie may disagree across host and producer arithmetic.
    double x=abs(w.x),y=abs(w.y),z=abs(w.z);
    double pad=2e-6*(1+len(v)+a.r);
    if(min({x,y,z,abs(x-y-z),abs(y-x-z),abs(z-x-y)})<=pad)return Unknown;
    unsigned m=1u<<sector(w);
    if(a.full&m)return Blocked;
    return a.unknown&m?Unknown:Clear;
}
struct Site {Ray ray;V v;double weight;};
vector<Site> samples(const Law& a,int n){
    V d=a.d;double rho=a.r/len(d);
    assert(rho>0&&rho<1);
    double cap=rho*rho/(1+sqrt(1-rho*rho));
    V k=norm(d),p=norm(cross(k,abs(k.x)<.8?V{1,0,0}:V{0,1,0})),q=cross(k,p);
    vector<Site> out;out.reserve(n);
    for(int i=0;i<n;i++){
        // Equal solid angle in the cone seen from the displaced origin.
        double z=1-(i+.5)*cap/n,phi=6.283185307179586*fmod(a.key/4294967296.+i*.381966011250105,1.);
        V w=k*z+(p*cos(phi)+q*sin(phi))*sqrt(max(0.,1-z*z));
        double l=len(d)*(z-sqrt(max(0.,rho*rho+z*z-1)));
        // Unit incident radiance, independent anisotropic two-sided detector.
        double weight=6.283185307179586*cap/n*(.25+.75*w.y*w.y)*(.7+.3*w.x);
        out.push_back({{a.o,w,l},w*l,weight});
    }
    return out;
}
struct Stats {
    long jobs=0,hidden=0,mixed=0,thin=0,overlap=0,queries=0,unknown=0,clear=0,blocked=0,
         falseOpen=0,falseDark=0,badOwner=0,hiddenAnswered=0,multiAnswered=0,thinAnswered=0,addedClear=0,addedDark=0,thinLit=0,thinOpen=0,secondaryPossible=0,secondaryWrong=0;
    double peak=0,sq=0;
    void report(const char* k){
        cout<<k;
        for(auto i:{jobs,hidden,mixed,thin,overlap,queries,unknown,clear,blocked,falseOpen,falseDark,badOwner,hiddenAnswered,multiAnswered,thinAnswered,addedClear,addedDark,thinLit,thinOpen,secondaryPossible,secondaryWrong})cout<<" "<<i;
        cout<<" "<<peak<<" "<<sqrt(sq/max(1L,jobs))<<"\n";
    }
};
template<int mode> int consume(const Tree& t,Ray ray,Decision a){
    if(a==Clear)return -1;
    if(mode==0&&a==Blocked)return 1;
    Hit h;t.query<mode>(ray,h);return mode==0?(h.id>=0?1:-1):h.id;
}
int main(int argc,char** argv){
    assert(argc==8);
    auto t0=Clock::now();auto tris=load<Triangle>(argv[1]);auto laws=load<Law>(argv[2]);
    double input=ms(t0);t0=Clock::now();Tree t(tris);double build=ms(t0);
    V eye={atof(argv[3]),atof(argv[4]),atof(argv[5])};
    int n=atoi(argv[6]);assert(n>0);
    bool verify=atoi(argv[7])!=0;
    vector<vector<Site>> rays;Stats stats[3];
    for(auto& a:laws){
        assert(a.size<=4&&a.shape<=3);
        if(a.r>=len(V(a.d)))continue;
        rays.push_back(samples(a,n));
        auto& s=stats[a.onward?2:a.overflow?1:0];
        if(!verify)continue;
        V v=eye-a.o;Hit eyeHit;
        bool hidden=t.query<0>({a.o,norm(v),len(v)},eyeHit);
        s.jobs++;s.hidden+=hidden;
        int lit=0,answered=0,open=0;double value=0,truth=0;
        for(auto& site:rays.back()){
            Hit h;t.query<2>(site.ray,h);
            Decision a0=answer(a,site.v);
            assert(answer(a,site.v,false)==Unknown);
            assert(answer(a,V(a.d)+norm(V(a.d))*a.r)==Unknown);
            // A secondary launch can fall inside a camera tile's origin bounds.
            // Measure such coincidences separately from supported host work.
            if(a.onward){
                Law test=a;test.onward=0;
                Decision d=answer(test,site.v);
                s.secondaryPossible+=d!=Unknown;
                s.secondaryWrong+=d!=Unknown&&((d==Clear)!=(h.id<0));
            }
            Decision pre=answer(a,site.v,true,false);
            s.addedClear+=pre==Unknown&&a0==Clear;
            s.addedDark+=pre==Unknown&&a0==Blocked;
            auto b=consume<0>(t,site.ray,a0);
            auto owner=consume<1>(t,site.ray,a0);
            ++s.queries;s.unknown+=a0==Unknown;s.clear+=a0==Clear;s.blocked+=a0==Blocked;
            s.falseOpen+=a0==Clear&&h.id>=0;s.falseDark+=a0==Blocked&&h.id<0;
            if((owner!=h.id || (b<0)!=(h.id<0))&&s.falseOpen+s.falseDark+s.badOwner<5)
                cerr<<"disputed "<<a.key<<" light "<<a.light<<" shape "<<a.shape<<" verdict "<<a0
                    <<" world triangle "<<h.id<<" at "<<h.t<<" endpoint "<<site.ray.l<<"\n";
            s.badOwner+=owner!=h.id;s.overlap+=h.n>=2;s.multiAnswered+=h.n>=2&&a0!=Unknown;
            lit+=h.id<0;answered+=a0!=Unknown;open+=a0==Clear&&h.id<0;
            if(h.id<0)truth+=site.weight;
            if(b<0)value+=site.weight;
        }
        if(hidden)s.hiddenAnswered+=answered;
        if(lit>0&&lit<n)++s.mixed;
        if(lit>0&&lit*32<=n){++s.thin;s.thinAnswered+=answered;s.thinLit+=lit;s.thinOpen+=open;}
        s.peak=max(s.peak,abs(value-truth));s.sq+=(value-truth)*(value-truth);
    }
    cout.precision(9);
    cout<<"input "<<input<<" "<<build<<" "<<tris.size()<<" "<<laws.size()<<" "<<rays.size()<<" "<<n<<"\n";
    for(int i=0;i<3;i++)stats[i].report(i==0?"ordinary":i==1?"overflow":"secondary");
    for(int pass=0;pass<2;pass++)for(int j=0;j<5;j++){
        int route=pass?4-j:j;
        auto begin=Clock::now();double sum=0;
        for(size_t i=0,k=0;i<laws.size();i++){
            const auto& a=laws[i];if(a.r>=len(V(a.d)))continue;
            for(auto& site:rays[k]){
                Decision d=route==4?answer(a,site.v,true,false):(route&1?answer(a,site.v):Unknown);
                int id=(route<2||route==4)?consume<0>(t,site.ray,d):consume<1>(t,site.ray,d);
                sum+=site.weight*(id<0?1:(route<2||route==4)?0:(1+id%31)*.001);
            }
            k++;
        }
        cout<<"time "<<route<<" "<<ms(begin)<<" "<<sum<<"\n";
    }
}
