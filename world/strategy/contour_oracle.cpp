// Independent CPU geometry diagnostic. All lengths in packet metres.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <set>
#include <limits>
using namespace std;
struct V {
    double x,y,z;
    double operator[](int i)const{return i==0?x:i==1?y:z;}
    V operator+(V b)const{return{x+b.x,y+b.y,z+b.z};}
    V operator-(V b)const{return{x-b.x,y-b.y,z-b.z};}
    V operator*(double s)const{return{x*s,y*s,z*s};}
};
double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
V cross(V a,V b){return{a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
double len(V a){return sqrt(dot(a,a));}
V unit(V a){return a*(1/len(a));}
struct Box{
    V l{1e30,1e30,1e30},h{-1e30,-1e30,-1e30};
    void add(V a){l={min(l.x,a.x),min(l.y,a.y),min(l.z,a.z)};
                  h={max(h.x,a.x),max(h.y,a.y),max(h.z,a.z)};}
    bool touches(V o,V d,double r,double far)const{
        // Axis-aligned enclosure of o + u*(d + ball(r)).
        double near=0;
        for(int i=0;i<3;i++){
            double a=l[i]-o[i]-1e-12,b=h[i]-o[i]+1e-12,v=d[i]-r,w=d[i]+r;
            if((w==0&&a>0)||(v==0&&b<0))return false;
            if(w>0)near=max(near,a/w);else if(w<0)far=min(far,a/w);
            if(v>0)far=min(far,b/v);else if(v<0)near=max(near,b/v);
            if(near>far)return false;
        }
        return true;
    }
};
struct Tri{V p[3];Box box;int id;};
vector<Tri> tri;
struct Node{Box box;int a,b,end;};
vector<Node> tree;
int build(int a,int b){
    int id=tree.size();tree.push_back({});
    Box q;for(int i=a;i<b;i++){q.add(tri[i].box.l);q.add(tri[i].box.h);}
    if(b-a>6){
        V s=q.h-q.l;int k=s.y>s.x?1:0;if(s.z>s[k])k=2;
        int m=(a+b)/2;
        nth_element(tri.begin()+a,tri.begin()+m,tri.begin()+b,[k](const Tri&a,const Tri&b){
            return a.box.l[k]+a.box.h[k]<b.box.l[k]+b.box.h[k];});
        build(a,m);build(m,b);b=a;
    }
    tree[id]={q,a,b,int(tree.size())};return id;
}
int ray(V o,V w,double &limit){
    int id=-1;
    for(int i=0;i<int(tree.size());){
        auto &n=tree[i++];
        if(!n.box.touches(o,w,0,limit)){i=n.end;continue;}
        for(int j=n.a;j<n.b;j++){
            auto p=tri[j].p;V a=p[1]-p[0],b=p[2]-p[0],s=o-p[0],h=cross(w,b),q=cross(s,a);
            double d=dot(a,h);if(d==0)continue;
            double u=dot(s,h)/d,v=dot(w,q)/d;
            if(u<0||v<0||u+v>1)continue;
            double t=dot(b,q)/d;if(t>0&&t<limit){limit=t;id=j;}
        }
    }
    return id;
}
struct Span{double lo,hi;int a,b,j;};
struct Cut{double x;int edge;};
// Intersect one triangle with a meridian through the source axis.
// A chord in this plane is linear in (axial depth, transverse offset).
// Clip both sides of the tangent cone, its tangent depth and the
// exterior of the sphere. This leaves at most two shadow intervals.
void cut(int j,V o,V k,V x,V y,double d,double r,double t,vector<Span>&out){
    V p[3];double s[3];
    for(int i=0;i<3;i++){p[i]=tri[j].p[i]-o;s[i]=dot(p[i],y);}
    V q[2];int e[2],n=0;
    for(int i=0;i<3;i++){
        int h=(i+1)%3;if((s[i]>0)==(s[h]>0))continue;
        q[n]=p[i]+(p[h]-p[i])*(s[i]/(s[i]-s[h]));e[n++]=tri[j].id*3+i;
    }
    if(n!=2)return;
    V a=q[0],b=q[1]-q[0];double z=dot(a,k),dz=dot(b,k),u=dot(a,x),du=dot(b,x);
    double l=0,h=1;
    auto plane=[&](double f,double g){
        if(g>0)l=max(l,-f/g);else if(g<0)h=min(h,-f/g);else if(f<0)h=-1;
    };
    plane(z-1e-10,dz);plane(d-r*r/d-z,-dz);plane(t*z-u,t*dz-du);plane(t*z+u,t*dz+du);
    if(l>=h)return;
    auto add=[&](double a,double b){
        if(a>=b)return;
        Cut i{clamp((u+du*a)/(z+dz*a)/t,-1.,1.),a==0?e[0]:(a>l?-1-tri[j].id:-10000001-tri[j].id)};
        Cut k{clamp((u+du*b)/(z+dz*b)/t,-1.,1.),b==1?e[1]:(b<h?-1-tri[j].id:-10000001-tri[j].id)};
        if(i.x>k.x)swap(i,k);
        if(k.x>i.x)out.push_back({i.x,k.x,i.edge,k.edge,j});
    };
    V c=a-k*d;
    double A=dot(b,b),B=dot(c,b),C=dot(c,c)-r*r,H=B*B-A*C;
    if(H<=0||!A)add(l,h);
    else{add(l,min(h,(-B-sqrt(H))/A));add(max(l,(-B+sqrt(H))/A),h);}
}
struct Stats{
    set<int> edges,active,nearest;
    set<pair<int,int>> rims;
    int innerSections=0;
    int maxRuns=0,maxInner=0,both=0,mismatch=0,checks=0,lines=0;
    double clear=0,minGap=2;
    void emit(int candidates,int tag,int owner,V o,V n)const{
        printf("%d %zu %zu %zu %d %d %d %d %d %.11g %.11g %zu",candidates,active.size(),
            nearest.size(),edges.size(),maxRuns,maxInner,both,mismatch,checks,clear/lines,minGap,size_t(count_if(edges.begin(),edges.end(),[](int i){return i<0;})));
        printf(" %d %d %.17g %.17g %.17g %.17g %.17g %.17g",tag,owner,o.x,o.y,o.z,n.x,n.y,n.z);
        printf(" %zu %d",rims.size(),innerSections);
        for(int e:edges)printf(" %d",e);
        puts("");
    }
};
void measure(V o,V k,double d,double r,int lines,int pose,int lamp,int px,int py,int tag,int owner,V normal){
    vector<int> ids;
    for(int i=0;i<int(tree.size());){
        auto &n=tree[i++];
        if(!n.box.touches(o,k*d,r,1)){i=n.end;continue;}
        for(int j=n.a;j<n.b;j++)if(tri[j].box.touches(o,k*d,r,1))ids.push_back(j);
    }
    V X=unit(cross(k,abs(k.z)<.8?V{0,0,1}:V{1,0,0})),Y=cross(k,X);
    double t=r/sqrt(d*d-r*r),cap=r*r/(d*d)/(1+sqrt(1-r*r/(d*d)));
    auto mass=[&](double v){double c=sqrt(1+v*v*t*t);return copysign(v*v*t*t/(c*(1+c)*cap)*.5,v);};
    Stats st[2];vector<Span> spans;
    for(int i=0;i<lines;i++){
        double angle=M_PI*(i+.317)/lines;V x=X*cos(angle)+Y*sin(angle),y=cross(k,x);
        spans.clear();for(int j:ids)cut(j,o,k,x,y,d,r,t,spans);
        sort(spans.begin(),spans.end(),[](auto a,auto b){return a.lo<b.lo;});
        for(int g=0;g<2;g++){
            if(!g&&i%4)continue;
            auto &s=st[g];s.lines++;
            double h=-1;int edge=0,runs=0,inner=0;
            auto gap=[&](double z,int b){
                if(z<=h+1e-10)return;
                runs++;s.clear+=mass(z)-mass(h);
                if(h>-1+1e-10)s.edges.insert(edge);
                if(z<1-1e-10)s.edges.insert(b);
                if(h>-1+1e-10&&z<1-1e-10){inner++;s.rims.insert(minmax(edge,b));s.minGap=min(s.minGap,(z-h)*.5);}
            };
            for(auto a:spans){
                s.active.insert(a.j);gap(a.lo,a.a);
                if(a.lo<h-1e-10)s.both=1;
                if(a.hi>h){h=a.hi;edge=a.b;}
            }
            gap(1,0);s.innerSections+=inner>0;s.maxRuns=max(s.maxRuns,runs);s.maxInner=max(s.maxInner,inner);
        }
        for(int j=0;j<6;j++){
            double v=(2*(j+.381966)/6-1);V w=unit(k+x*(t*v));
            double z=d*dot(k,w),limit=z-sqrt(max(0.,r*r-(d*d-z*z)));
            int hit=ray(o,w,limit);
            bool predicted=any_of(spans.begin(),spans.end(),[&](auto a){return a.lo<=v&&v<=a.hi;});
            for(int g=0;g<2;g++)if(g||!(i%4)){
                auto&s=st[g];s.checks++;s.mismatch+=(hit>=0)!=predicted;
                if(hit>=0)s.nearest.insert(hit);
            }
        }
    }
    for(int g=0;g<2;g++){printf("%d %d %d %d %d ",pose,lamp,px,py,st[g].lines);st[g].emit(ids.size(),tag,owner,o,normal);}
}
V readV(){V v;if(fread(&v,sizeof v,1,stdin)!=1)abort();return v;}
int main(int argc,char**argv){
    if(argc!=6)return 1;
    int count=atoi(argv[1]),stride=atoi(argv[2]),lines=atoi(argv[3]),pose=atoi(argv[4]);
    V eye=readV(),f=readV(),right=readV(),up=readV(),a=readV(),b=readV(),rad=readV();
    tri.resize(count);for(auto&t:tri){t.id=int(&t-tri.data());for(auto&p:t.p){p=readV();t.box.add(p);}}
    build(0,count);
    auto probe=[&](int x,int y,int tag,int owner,V o,V n){
        for(int k=0;k<2;k++){
            V d=(k?b:a)-o;double r=k?rad.y:rad.x;
            if(dot(n,d)<=r)continue;
            measure(o,unit(d),len(d),r,lines,pose,k,x,y,tag,owner,n);
        }
    };
    for(int y=stride/2;y<2160;y+=stride)for(int x=stride/2;x<3840;x+=stride)
    for(int tag=0;tag<=atoi(argv[5]);tag++){
        V w=f+right*((x+.5+4*tag)/1920-1)+up*(1-(y+.5)/1080);
        double z=1e20;int j=ray(eye,w,z);if(j<0)continue;
        auto p=tri[j].p;V n=unit(cross(p[1]-p[0],p[2]-p[0]));if(dot(n,w)>0)n=n*(-1);
        probe(x,y,tag,tri[j].id,eye+w*z+n*.0003,n);
    }
    V key;
    while(fread(&key,sizeof key,1,stdin)==1){
        V o=readV(),n=readV();
        probe(int(key.x),int(key.y),2,int(key.z),o,n);
    }
}
