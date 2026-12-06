#pragma once
// Experimental shadow geometry compiler. No camera or material interpolation.
// See ../compiler/README.md for support, error and arithmetic assumptions.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <vector>

namespace chart {
using Id=std::uint32_t;
using Point=std::array<float,3>;
struct Hash {
    std::size_t operator()(const Point& p) const {
        std::size_t h=0;
        for(float v:p)h=h*1000003u+std::hash<float>{}(v);
        return h;
    }
};
struct Face {
    Id v[3];
    double error=0;
    bool residual=true;
};
constexpr int limit=16;
using Wide=__int128;
using Lattice=std::array<std::int64_t,3>;
inline double up(double x){return std::nextafter(x,std::numeric_limits<double>::infinity());}
inline Wide absWide(Wide a){return a<0?-a:a;}

// Encode binary32 exactly in a separate dyadic unit per coordinate.
// Reject beyond the integer predicate range. Differences fit in 40 magnitude
// bits, so all signed triple products and their spans fit in 128 bits.
inline bool lattice(const Point* p,int count,Lattice* out,int* exponent){
    for(int k=0;k<3;k++){
        float m=0;
        for(int i=0;i<count;i++)m=std::max(m,std::abs(p[i][k]));
        if(!std::isfinite(m))return false;
        std::frexp(m,&exponent[k]);
        exponent[k]-=39;
        for(int i=0;i<count;i++){
            double d=std::ldexp(double(p[i][k]),-exponent[k]);
            if(!std::isfinite(d)||std::trunc(d)!=d)return false;
            out[i][k]=std::int64_t(d);
        }
    }
    return true;
}
inline Wide area(const Lattice& a,const Lattice& b,const Lattice& c,int z){
    int x=(z+1)%3,y=(z+2)%3;
    return Wide(b[x]-a[x])*(c[y]-a[y])-Wide(b[y]-a[y])*(c[x]-a[x]);
}

// Replace an oriented cyclic triangle chain by another with the same
// projected boundary. All old and new areas must have one strict sign.
// Therefore their integer coverage functions agree off edges. Both closed
// supports are the closures of the corresponding open supports.
inline int replace(const Point* p,int n,const Id* ring,bool deep,double budget,double prior,Face* out){
    // p[0..n) outer loop, p[n] removed knot.
    Lattice q[limit+1];int exp[3];
    if(!lattice(p,n+1,q,exp))return 0;
    int z=0,a=0;
    double best=0;
    for(int i=0;i<n;i++)for(int k=0;k<3;k++){
        auto weight=std::ldexp(double(absWide(area(q[n],q[i],q[(i+1)%n],k))),-exp[k]);
        if(weight>best){best=weight;z=k;a=i;}
    }
    if(!best)return 0;
    Wide normal[3];
    for(int k=0;k<3;k++)normal[k]=area(q[n],q[a],q[(a+1)%n],k);
    int sign=normal[z]>0?1:-1;
    Wide low=0,high=0;
    for(int i=0;i<n;i++){
        if(area(q[n],q[i],q[(i+1)%n],z)*sign<=0)return 0;
        Wide h=0;
        for(int k=0;k<3;k++)h+=normal[k]*(q[i][k]-q[n][k]);
        low=std::min(low,h);high=std::max(high,h);
    }
    // Both linear interpolants differ from the same affine plane by
    // residuals within the vertex interval. Its span bounds vertical error.
    double cost=prior;
    if(high!=low){
        if(!(budget>prior))return 0;
        double denominator=std::nextafter(double(absWide(normal[z])),0.);
        double span=std::ldexp(up(up(double(high-low))/denominator),exp[z]);
        cost=up(prior+span);
        if(cost>budget)return 0;
    }
    // Cheap search tries a single boundary fan. Extended search tries all
    // polygon splits via interval DP, retaining the first admissible split.
    int split[limit][limit]{};
    for(int d=2;d<n;d++)for(int i=0;i+d<n;i++){
        int j=i+d;
        for(int m=j-1;m>i;m--){
            if((m==i+1||split[i][m])&&(m+1==j||split[m][j])&&area(q[i],q[m],q[j],z)*sign>0){
                split[i][j]=m;break;
            }
            if(!deep)break;
        }
    }
    if(!split[0][n-1])return 0;
    int count=0;
    auto emit=[&](auto&& self,int i,int j)->void{
        if(j-i<2)return;
        int m=split[i][j];
        out[count++]={{ring[i],ring[m],ring[j]},cost,false};
        self(self,i,m);self(self,m,j);
    };
    emit(emit,0,n-1);
    return count;
}

struct Mesh {
    std::vector<Point> points;
    std::vector<Id> source;
    std::unordered_map<Point,Id,Hash> weld;
    std::vector<Face> faces;
    Id add(Point p,Id original){
        auto it=weld.emplace(p,Id(points.size()));
        if(it.second){points.push_back(p);source.push_back(original);}
        return it.first->second;
    }
    // Simultaneous, triangle-disjoint stars. Rebuild adjacency next pass.
    unsigned pass(bool deep,double budget){
        std::vector<unsigned> end(points.size()+1);
        for(auto &f:faces)for(auto i:f.v)end[i]++;
        unsigned total=0;
        for(auto &v:end){total+=v;v=total;}
        std::vector<unsigned> adjacent(total);
        for(unsigned j=0;j<faces.size();j++)for(auto i:faces[j].v)adjacent[--end[i]]=j;
        std::vector<unsigned char> mark(faces.size());
        unsigned removed=0;
        for(Id c=0;c<points.size();c++){
            unsigned n=end[c+1]-end[c];
            if(n<3||n>limit)continue;
            auto ids=adjacent.data()+end[c];
            Id start[limit],stop[limit],ring[limit];
            double prior=0;
            bool ok=true;
            for(unsigned j=0;j<n;j++){
                if(mark[ids[j]]){ok=false;break;}
                auto &f=faces[ids[j]];
                int k=f.v[0]==c?0:f.v[1]==c?1:2;
                start[j]=f.v[(k+1)%3];stop[j]=f.v[(k+2)%3];
                if(start[j]==c||stop[j]==c||start[j]==stop[j]){ok=false;break;}
                prior=std::max(prior,f.error);
            }
            if(!ok)continue;
            Point p[limit+1];p[n]=points[c];
            for(unsigned j=0;j<n;j++){
                unsigned k=j;
                while(k<n&&j&&start[k]!=stop[j-1])k++;
                if(k==n||std::find(ring,ring+j,start[k])!=ring+j){ok=false;break;}
                std::swap(start[k],start[j]);std::swap(stop[k],stop[j]);
                ring[j]=start[j];p[j]=points[ring[j]];
            }
            if(!ok||stop[n-1]!=start[0])continue;
            Face replacement[limit];
            int count=replace(p,n,ring,deep,budget,prior,replacement);
            if(!count)continue;
            removed++;
            for(unsigned j=0;j<n;j++){
                if(j<unsigned(count))faces[ids[j]]=replacement[j];
                mark[ids[j]]=j<unsigned(count)?1:2;
            }
        }
        if(removed){
            unsigned written=0;
            for(unsigned j=0;j<faces.size();j++)if(mark[j]!=2)faces[written++]=faces[j];
            faces.resize(written);
        }
        return removed;
    }
    void simplify(int effort,double budget){
        weld.clear();
        for(int i=0;i<(effort==1?1:4);i++)if(!pass(effort==2,budget))break;
    }
};
}
