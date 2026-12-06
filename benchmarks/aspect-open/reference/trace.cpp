// Independent double precision native box-filter reference. See README for
// transport conventions. No player intersections, lookup grids or masks.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
struct V { double a[3]; double& operator[](int i){return a[i];} };
istream& operator>>(istream& s,V& v){return s>>v[0]>>v[1]>>v[2];}
V operator+(V a,V b){for(int i=0;i<3;i++)a[i]+=b[i];return a;}
V operator-(V a,V b){for(int i=0;i<3;i++)a[i]-=b[i];return a;}
V operator*(V a,V b){for(int i=0;i<3;i++)a[i]*=b[i];return a;}
V operator*(V a,double t){return a*V{t,t,t};}
double dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V unit(V a){return a*(1/sqrt(dot(a,a)));}
V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
constexpr V white{1,1,1};
constexpr double pi=3.14159265358979323846;
uint64_t state;
double rng(){
  uint64_t z=(state+=0x9e3779b97f4a7c15ULL);
  z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
  z=(z^(z>>27))*0x94d049bb133111ebULL;
  return ((z^(z>>31))>>12)*0x1p-52+0x1p-53;
}
V around(V n,double c){
  V u=unit(cross(n,abs(n[0])<.9?V{1,0,0}:V{0,1,0}));
  double t=2*pi*rng();
  return n*c+(u*cos(t)+cross(n,u)*sin(t))*sqrt(1-c*c);
}
struct Sheet {int k,u,v,id,mat; V lo,hi,rgb;};
struct Lamp {V p;double w,h;V L;};
vector<Sheet> sheets;
vector<Lamp> lamps;
V camera[4],center,F;
double radius;
struct Node {V lo,hi;int a,b,end;};
vector<Node> tree;
void build(int a,int b){
  Node t{white*1e20,white*(-1e20),a,b,0};
  for(int i=a;i<b;i++)for(int j=0;j<3;j++){
    t.lo[j]=min(t.lo[j],sheets[i].lo[j]-1e-10);
    t.hi[j]=max(t.hi[j],sheets[i].hi[j]+1e-10);
  }
  int id=tree.size();tree.push_back(t);
  if(b-a>4){
    V span=t.hi-t.lo;int k=span[1]>span[0];if(span[2]>span[k])k=2;
    int m=(a+b)/2;
    nth_element(sheets.begin()+a,sheets.begin()+m,sheets.begin()+b,[k](Sheet x,Sheet y){
      return x.lo[k]+x.hi[k]<y.lo[k]+y.hi[k];});
    tree[id].b=a;build(a,m);build(m,b);
  }
  tree[id].end=tree.size();
}
struct Hit {int i;double t;};
Hit hit(V p,V d,bool segment=false){
  Hit h{-2,segment?1.-1e-9:1e30};
  V v=center-p,inv{1/d[0],1/d[1],1/d[2]};
  double dd=dot(d,d),t=dot(v,d)/dd;
  V e=v-d*t;double disc=(radius*radius-dot(e,e))/dd;
  if(disc>=0){
    double x=t-sqrt(disc);if(x<=1e-9)x=t+sqrt(disc);
    if(x>1e-9&&x<h.t){h={-1,x};if(segment)return h;}
  }
  for(int i=0;i<(int)tree.size();){
    Node &n=tree[i];double near=0,far=h.t;
    for(int j=0;j<3;j++){
      if(!d[j]){if(p[j]<n.lo[j]||p[j]>n.hi[j])far=-1;continue;}
      double x=(n.lo[j]-p[j])*inv[j],y=(n.hi[j]-p[j])*inv[j];
      near=max(near,min(x,y));far=min(far,max(x,y));
    }
    if(near>far){i=n.end;continue;}
    i++;
    for(int j=n.a;j<n.b;j++){
      Sheet &r=sheets[j];if(!d[r.k])continue;
      double x=(r.lo[r.k]-p[r.k])*inv[r.k];
      if(x<=1e-9||x>h.t||(x==h.t&&(h.i<0||sheets[h.i].id<r.id)))continue;
      double a=p[r.u]+x*d[r.u],b=p[r.v]+x*d[r.v];
      if(a>=r.lo[r.u]&&a<=r.hi[r.u]&&b>=r.lo[r.v]&&b<=r.hi[r.v]){
        h={j,x};if(segment)return h;
      }
    }
  }
  return h;
}
double hash2(int i,int j){
  uint32_t x=i*1597334677u^j*3812015801u;
  x=(x^(x>>16))*2246822519u;return (x^(x>>13))*0x1p-32;
}
double noise(double x,double y){
  int i=floor(x),j=floor(y);x-=i;y-=j;
  double a=x*x*(3-2*x),b=y*y*(3-2*y);
  return (1-b)*((1-a)*hash2(i,j)+a*hash2(i+1,j))+b*((1-a)*hash2(i,j+1)+a*hash2(i+1,j+1));
}
V coat(Sheet r,V p){
  double x=p[r.u]+.31*p[r.k],y=p[r.v]-.17*p[r.k],g=noise(3*x,3*y);
  double m=.84+.14*g+.08*noise(23*x,23*y)+.06*noise(63*x,63*y);
  if(r.mat){
    double v=(y+.117)/.54,u=(x+.23)/1.08+.5*(int(floor(v))&1);
    double d=min(1.08*abs(u-round(u)),.54*abs(v-round(v)));
    m*=(.84+.17*hash2(floor(u),floor(v))+.08*noise(5*x,58*y+4*g))*(.48+.52*min(1.,d/.012));
  }
  V c=r.rgb*m;for(double &a:c.a)a=min(.99,a);return c;
}
// Output total, multi-matte or post-matte specular, last two orders,
// sphere / water / unscattered specular panel fractions and primary ID change.
struct Sum {V total{},indirect{},tail{};double ball=0,water=0,glint=0,mixed=0;int first=-9;};
void trace(V p,V d,int limit,Sum& s){
  V w=white;int matte=0;bool spec=false,post=false;
  auto add=[&](V c,int order){
    s.total=s.total+c;
    if(matte>1||post)s.indirect=s.indirect+c;
    if(order>limit-2)s.tail=s.tail+c;
  };
  for(int depth=0;depth<=limit;depth++){
    auto h=hit(p,d);
    if(!depth){
      if(s.first==-9)s.first=h.i;
      s.mixed+=s.first!=h.i;s.ball+=h.i==-1;s.water+=h.i>=0&&sheets[h.i].mat<0;
    }
    if(spec&&d[1]>0)for(auto l:lamps){
      double t=(l.p[1]-p[1])/d[1];V q=p+d*t-l.p;
      if(t>1e-9&&t<h.t&&abs(q[0])<=l.w/2&&abs(q[2])<=l.h/2){
        add(w*l.L,depth);if(!matte)s.glint++;
      }
    }
    if(h.i==-2||depth==limit)return;
    p=p+d*h.t;V n{};
    if(h.i==-1)n=unit(p-center);
    else {auto &r=sheets[h.i];p[r.k]=r.lo[r.k];n[r.k]=d[r.k]>0?-1:1;}
    spec=h.i==-1||sheets[h.i].mat<0;
    if(spec){
      post|=matte>0;double mu=-dot(n,d);V m=d+n*(2*mu);
      if(h.i==-1){
        V l=around(m,1-rng()*(1-cos(.032)));double v=dot(n,l);if(v<=0)return;
        double f=pow(1-dot(l,unit(l-d)),5);
        w=w*(F+(white-F)*f)*min(1.,v/mu);d=l;
      }else{
        double e=1.333,b=sqrt(e*e-1+mu*mu),a=(mu-b)/(mu+b),c=(e*e*mu-b)/(e*e*mu+b);
        w=w*(.5*(a*a+c*c));d=m;
      }
    }else{
      matte++;w=w*coat(sheets[h.i],p);
      for(auto l:lamps){
        V v=l.p-p;v[0]+=l.w*(rng()-.5);v[2]+=l.h*(rng()-.5);
        double c=dot(n,v),r=dot(v,v);
        if(c>0&&v[1]>0&&hit(p,v,true).i==-2)add(w*l.L*(l.w*l.h*c*v[1]/(pi*r*r)),depth+1);
      }
      d=around(n,sqrt(rng()));
    }
  }
}
int main(int argc,char** argv){
  if(argc!=9&&argc!=10)return 2;
  bool grid=argc==10;
  if(grid&&string(argv[9])!="grid")return 2;
  int x=stoi(argv[1]),y=stoi(argv[2]),w=stoi(argv[3]),h=stoi(argv[4]),side=stoi(argv[5]),
      seed=stoi(argv[6]),depth=stoi(argv[7]),channels=stoi(argv[8]);
  if((grid&&side%2)||x<0||y<0||w<1||h<1||x+w>3840||y+h>2160||side<1||depth<1||(channels!=3&&channels!=13))return 2;
  double pad;for(V &v:camera)cin>>v>>pad;
  int nl,nr;cin>>center>>radius>>F>>nl>>nr;if(!cin||nl<1||nr<1)return 3;
  lamps.resize(nl);for(auto &l:lamps)cin>>l.p>>l.w>>l.h>>l.L;
  for(int i=0;i<nr;i++){
    Sheet r{};cin>>r.k;if(!cin||r.k<0||r.k>2)return 3;
    r.u=r.k==0?1:0;r.v=r.k==2?1:2;r.id=i;
    cin>>r.lo[r.k]>>r.lo[r.u]>>r.hi[r.u]>>r.lo[r.v]>>r.hi[r.v]>>r.rgb>>r.mat;
    if(!cin)return 3;r.hi[r.k]=r.lo[r.k];sheets.push_back(r);
  }
  build(0,nr);
  for(int j=y;j<y+h;j++)for(int i=x;i<x+w;i++){
    state=((uint64_t(seed)<<32)|(j*3840+i))*0xd6e8feb86659fd93ULL;
    Sum s;
    for(int b=0;b<side;b++)for(int a=0;a<side;a++){
      double ex=grid?.25+.5*(a&1):(a+rng())/side;
      double ey=grid?.25+.5*(b&1):(b+rng())/side;
      double u=(i+ex)/1920.-1,v=1-(j+ey)/1080.;
      trace(camera[0],unit(camera[1]+camera[2]*u+camera[3]*v),depth,s);
    }
    float out[13];int k=0;
    for(V v:{s.total,s.indirect,s.tail})for(double t:v.a)out[k++]=t/(side*side);
    for(double t:{s.ball,s.water,s.glint,s.mixed})out[k++]=t/(side*side);
    if(fwrite(out,sizeof(float),channels,stdout)!=size_t(channels))return 4;
  }
  return fflush(stdout)!=0;
}
