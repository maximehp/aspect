// Sparse native pixel centres. Geometric two-sided triangles, deliberately ignore alpha.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>
using namespace std;
struct V {double x,y,z;
 double operator[](int k)const{return k==0?x:k==1?y:z;}
 V operator+(V b)const{return{x+b.x,y+b.y,z+b.z};}
 V operator-(V b)const{return{x-b.x,y-b.y,z-b.z};}
 V operator*(double b)const{return{x*b,y*b,z*b};}
};
double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
V cross(V a,V b){return{a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
V read(){V v;cin>>v.x>>v.y>>v.z;return v;}
struct Tri{V a,b,c;int id,g;};
struct Box{double lo[3]={1e30,1e30,1e30},hi[3]={-1e30,-1e30,-1e30};int l,r,mid=-1;
 void add(V p){for(int k=0;k<3;k++){lo[k]=min(lo[k],p[k]);hi[k]=max(hi[k],p[k]);}}
};
struct Tree{
 vector<Tri> t; vector<Box> b;
 int build(int l,int r){
  Box h;h.l=l;h.r=r;for(int i=l;i<r;i++){h.add(t[i].a);h.add(t[i].b);h.add(t[i].c);}
  int j=b.size();b.push_back(h);
  if(r-l>12){int k=0;for(int i=1;i<3;i++)if(h.hi[i]-h.lo[i]>h.hi[k]-h.lo[k])k=i;
   int m=(l+r)/2;nth_element(t.begin()+l,t.begin()+m,t.begin()+r,[k](const Tri&a,const Tri&b){return a.a[k]+a.b[k]+a.c[k]<b.a[k]+b.b[k]+b.c[k];});
   build(l,m);int q=build(m,r);b[j].mid=q;}
  return j;
 }
 void hit(int j,V e,V d,double& best,int& id,int& g)const{
  auto& h=b[j];double a=0,z=best;
  for(int k=0;k<3;k++){double x=(h.lo[k]-e[k])/d[k],y=(h.hi[k]-e[k])/d[k];a=max(a,min(x,y));z=min(z,max(x,y));if(a>z)return;}
  if(h.mid>=0){hit(j+1,e,d,best,id,g);hit(h.mid,e,d,best,id,g);return;}
  for(int i=h.l;i<h.r;i++){auto& v=t[i];V u=v.b-v.a,w=v.c-v.a,p=cross(d,w),s=e-v.a,q=cross(s,u);double det=dot(u,p);
   if(abs(det)<1e-16)continue;double x=dot(s,p)/det,y=dot(d,q)/det,f=dot(w,q)/det;
   if(x>=0&&y>=0&&x+y<=1&&f>1e-7&&f<best){best=f;id=v.id;g=v.g;}}
 }
};
int main(){
 int n,m,g;cin>>n>>m>>g;vector<V> p(n);for(auto&v:p)v=read();
 vector<Tri> orig(m);for(auto&v:orig){int a,b,c;cin>>a>>b>>c>>v.id>>v.g;v.a=p[a];v.b=p[b];v.c=p[c];}
 Tree old;V prev{};vector<V> before;
 for(int f:{0,1,31,32,47,48}){
  V e=read(),a=read(),r=read(),u=read();vector<V> off(g);for(auto&v:off)v=read();
  Tree now;now.t=orig;for(auto&v:now.t){V o=off[v.g];v.a=v.a+o;v.b=v.b+o;v.c=v.c+o;}now.build(0,m);
  int hits=0,moving=0,hidden=0;double near=1e30;
  for(int y=30;y<2160;y+=60)for(int x=30;x<3840;x+=60){
   V d=a+r*(2*(x+.5)/3840-1)+u*(1-2*(y+.5)/2160);double z=1e30;int id=-1,k=0;now.hit(0,e,d,z,id,k);
   if(id<0)continue;hits++;moving+=k!=0;near=min(near,z);
   if(f==1||f==32||f==48){V q=e+d*z-off[k]+before[k];double t=1-1e-5;int i=-1,j=0;old.hit(0,prev,q-prev,t,i,j);hidden+=i>=0;}
  }
  cout<<f<<" "<<hits<<" "<<moving<<" "<<near<<" "<<hidden<<"\n";old=move(now);prev=e;before=off;
 }
 return !cin;
}
