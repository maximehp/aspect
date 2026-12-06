// Isolated correctness checks. Compile as C++17 with assertions enabled.
#include "../engine/chart.h"
#include <cassert>
#include <iostream>
using namespace chart;

static Mesh star(float lift=0){
    Mesh m;
    for(Point p:std::array<Point,5>{{{0,0,lift},{-1,-1,0},{1,-1,0},{1,1,0},{-1,1,0}}})
        m.add(p,Id(m.points.size()));
    for(Id i=1;i<=4;i++)m.faces.push_back({{0,i,i%4+1}});
    return m;
}

static double orient(Point p,Point q,double x,double y){
    return (double(q[0])-p[0])*(y-p[1])-(double(q[1])-p[1])*(x-p[0]);
}
static double height(const Mesh& m,double x,double y,double& bound){
    for(auto &f:m.faces){
        auto a=m.points[f.v[0]],b=m.points[f.v[1]],c=m.points[f.v[2]];
        double den=orient(a,b,c[0],c[1]);assert(den>0);
        double i=orient(b,c,x,y)/den,j=orient(c,a,x,y)/den,k=orient(a,b,x,y)/den;
        if(std::min({i,j,k})<0)continue;
        bound=f.error;
        return i*a[2]+j*b[2]+k*c[2];
    }
    return NAN;
}
int main(){
    for(int effort:{1,2}){
        auto m=star();
        assert(m.add({-0.f,0,0},99)==0); // same depth across an attribute seam
        for(auto &p:m.points)p[2]=.25f*p[0]+.125f*p[1];
        m.simplify(effort,0);
        assert(m.faces.size()==2&&m.faces[0].error==0);
        auto hole=star();hole.faces.pop_back();
        hole.simplify(effort,1);assert(hole.faces.size()==3);
        auto reversed=star();std::swap(reversed.faces[1].v[1],reversed.faces[1].v[2]);
        reversed.simplify(effort,1);assert(reversed.faces.size()==4);
        auto fork=star();fork.faces.push_back(fork.faces.front());
        fork.simplify(effort,1);assert(fork.faces.size()==5);
        auto folded=star();folded.points[0][0]=2;
        folded.simplify(effort,10);assert(folded.faces.size()==4);
        auto tiny=star(std::ldexp(1.f,-40));
        tiny.simplify(effort,0);assert(tiny.faces.size()==4);
        auto spike=star(.01f);spike.simplify(effort,.009);assert(spike.faces.size()==4);
        spike.simplify(effort,.021);assert(spike.faces.size()==2);
        assert(spike.faces[0].error>=.01&&spike.faces[0].error<=.021);
        auto extreme=star();extreme.points[0][0]=std::ldexp(1.f,-60);
        extreme.simplify(effort,1);assert(extreme.faces.size()==4);
    }
    // A smooth but nonplanar patch, with a hole, an isolated ridge and
    // multiple rounds of overlapping neighbourhood edits. Compare heights
    // independently at interior, exterior and missing-support locations.
    Mesh grid;
    constexpr Id side=18;
    for(Id y=0;y<side;y++)for(Id x=0;x<side;x++){
        float h=(x==4&&y==6)?.5f:float((x*x+3*y*y)%11)/2048;
        grid.add({float(x),float(y),h},y*side+x);
    }
    for(Id y=1;y<side;y++)for(Id x=1;x<side;x++){
        if(x==10&&y>7&&y<13)continue;
        Id i=(y-1)*side+x-1;
        grid.faces.push_back({{i,i+1,i+side}});
        grid.faces.push_back({{i+side,i+1,i+side+1}});
    }
    auto compact=grid;
    compact.simplify(2,.035);
    assert(compact.faces.size()<grid.faces.size()*3/4);
    for(int j=-4;j<140;j++)for(int i=-4;i<140;i++){
        double x=(i+.231)/8,y=(j+.673)/8,b=0;
        double z=height(grid,x,y,b),r=height(compact,x,y,b);
        assert(std::isnan(z)==std::isnan(r));
        if(std::isfinite(z))assert(std::abs(z-r)<=b+1e-12&&b<=.035);
    }
    std::cout<<"Chart support, rejection and cumulative height checks passed.\n";
}
