// Exercise the two source predicates in hostexec.metal independently of
// Blender. The shim supplies the already offset point and two sphere lights.
// There is no host scattering, reconstruction or scheduler here.
#include <cassert>
#include <cmath>
#include <cstdio>
#include <string>
#include <fstream>
#include <vector>
#include <algorithm>
#include "../../sdk/tests/test_opencl.h"

using V=double __attribute__((ext_vector_type(3)));
static double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static V unit(V a){return a/std::sqrt(dot(a,a));}
static V rounded(V a){return {float(a.x),float(a.y),float(a.z)};}
int main(){
    std::string s=read("hostexec.metal");
    auto i=s.find("inline bool hx_line("),j=s.find("// Pull the support");
    assert(i<j&&j<s.size());
    s=s.substr(i,j-i);
    i=s.find("float3 p,");assert(i<s.size());
    s.insert(i,"const __global KernelLight *lights,");
    s=R"(
typedef struct {float radius;} Spot;
typedef struct {float3 co;Spot spot;float b,c,d;} KernelLight;
#define device __global
#define ray_offset(p,n) n
#define reduce_max(v) fmax((v).x,fmax((v).y,(v).z))
#define kernel_data_fetch(name,index) name[index]
static )"+s+R"(
__kernel void contacts(__global float4 *v,__global int *out){
    uint i=get_global_id(0);
    if(i%7)return;
    v+=i;
    __global const KernelLight *l=(__global const KernelLight *)(v+3);
    out[i/7]=(int)hx_line(l,v[0].xyz,v[1].xyz,v[2].xyz,false,0.f)
         +2*(int)hx_line(l,v[0].xyz,v[1].xyz,(float3)(0,0,1),true,v[2].w);
}
)";
    unsigned seed=59;
    auto rnd=[&](){seed=1664525u*seed+1013904223u;return double(seed>>8)/16777216.;};
    auto vec=[&](){return V{2*rnd()-1,2*rnd()-1,2*rnd()-1};};
    std::vector<float> data;std::vector<bool> hit;
    auto add=[&](V a,double t){data.insert(data.end(),{float(a.x),float(a.y),float(a.z),float(t)});};
    for(int n=0;n<65536;n++){
        double scale=std::exp2(16*rnd()-8);
        V p=rounded(vec()*scale),q=rounded(p+vec()*(scale*.0003));
        V w=unit(vec());w.z=std::fabs(w.z);
        add(p,0);add(q,0);add(w,w.z);
        bool yes=false;
        for(int l=0;l<2;l++){
            double r=float(scale*(.00001+.25*rnd()));
            V a=(l?q:p)+w*(scale*(.1+rnd()))+unit(vec())*(r*(l?1.00001:.99999));
            V v=rounded(n%3?a:vec()*scale);
            add(v,0);add(V{r,0,0},0);
            for(V x:{p,q}){
                V u=v-x,t=u-std::max(0.,dot(w,u))*w;
                yes|=dot(t,t)<=r*r;
            }
        }
        hit.push_back(yes);
    }
    auto v=launch(s,data,hit.size());
    int lines=0,rings=0,hits=0;
    for(size_t n=0;n<v.size();n++){
        assert(v[n]>=0&&v[n]<=3&&(!hit[n]||v[n]==0));
        lines+=v[n]&1;rings+=v[n]>>1;hits+=hit[n];
    }
    assert(lines&&rings&&hits);
    printf("%zu cases, %d hits, %d line exclusions, %d annulus exclusions\n",v.size(),hits,lines,rings);
}
