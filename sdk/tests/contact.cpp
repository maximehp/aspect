// clang++ -std=c++17 -O2 -Iinclude tests/contact.cpp -o "$tmp/check"
// Add -DOPENCL_TEST -framework OpenCL to run the same cases on a Mac GPU.
#include <cassert>
#include <cmath>
#include <cstdio>
#include <string>
#include <fstream>
#include <vector>
#ifdef OPENCL_TEST
#include "test_opencl.h"
#endif

using float3=float __attribute__((ext_vector_type(3)));
#define V(x,y,z) float3{float(x),float(y),float(z)}
inline float dot(float3 a,float3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline float3 cross(float3 a,float3 b){return a.yzx*b.zxy-a.zxy*b.yzx;}
inline float length(float3 a){return std::sqrt(dot(a,a));}
using std::fabs;
static unsigned lane;
inline unsigned get_global_id(int){return lane;}
#include <aspect/contact.h>
#include <aspect/shifted.h>
#include <aspect/aperture.h>
#include "contact.cl"

#ifdef OPENCL_TEST
static void gpu(const std::vector<float>& data,const std::vector<int>& expected) {
    std::string src="#define inline static inline\n#define V(x,y,z) ((float3)(x,y,z))\n"+read("include/aspect/contact.h")+
        read("include/aspect/shifted.h")+read("include/aspect/aperture.h")+read("tests/contact.cl");
    assert(launch(src,data,expected.size())==expected);
    puts("OpenCL contact cases passed");
}
#endif
// Independent double plane intersection and oriented sides. Do not
// reuse either homogeneous contact formula to verify predicted skips.
using D=double __attribute__((ext_vector_type(3)));
static D vec(float3 a){return {a.x,a.y,a.z};}
static D normal(D a,D b){return a.yzx*b.zxy-a.zxy*b.yzx;}
static double product(D a,D b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static bool truth(const float3 *p,int n,float3 o,float3 d) {
    D a=vec(p[0]),z=normal(vec(p[1])-a,vec(p[2])-a);
    double t=product(a-vec(o),z)/product(vec(d),z);
    if(!(t>.0002/std::sqrt(product(vec(d),vec(d)))&&t<1-.0004/std::sqrt(product(vec(d),vec(d)))))return false;
    D hit=vec(o)+t*vec(d);
    for(int i=0;i<n;i++){
        D v=vec(p[i]),e=vec(p[(i+1)%n])-v;
        if(product(normal(e,hit-v),z)<=0)return false;
    }
    return true;
}
static void verify(){
    unsigned seed=1;
    auto r=[&](){seed=1664525u*seed+1013904223u;return float(seed>>8)/8388608.f-1.f;};
    int cones=0,shifted=0,masks=0;
    for(int j=0;j<4096;j++){
        float3 o=V(r(),r(),r()),center=V(.3f*r(),.3f*r(),3.f);
        float3 p[5][3];
        AspectMask m={};
        for(auto &v:p){
            float3 c=o+V(r(),r(),1.5f+1.5f*r());
            for(auto &point:v)point=c+V(r(),r(),r());
            aspect_subtract(&m,v,3,o,center,.9f,.0002f,.0004f,.00008f);
        }
        for(int j=0;j<16;j++){
            float3 d=center+.5f*V(r(),r(),r());
            bool any=false;
            for(auto &v:p){
                AspectFace f=aspect_face(v[0],v[1],v[2]);
                bool correct=truth(v,3,o,d);
                any|=correct;
                float lo=.0002f/length(d),hi=1-.0004f/length(d);
                if(aspect_blocks(aspect_bind(f,o,.00008f),d,lo,hi)){assert(correct);cones++;}
                if(aspect_shifted(f,o,d,lo,hi,.00008f)){assert(correct);shifted++;}
            }
            if(aspect_mask_test(&m,d,.000002f)>0){assert(any);masks++;}
        }
    }
    assert(cones>0&&shifted>0&&masks>0);
    printf("double-checked blocked answers %d bound, %d shifted, %d union\n",cones,shifted,masks);
}
int main() {
    verify();
    std::vector<float> data;
    std::vector<int> expected;
    for(float w:{.015625f,.001953125f})
    for(float o:{0.f,-.005859375f,.005859375f})
    for(int i=-1024;i<=1024;i++)
    for(float hi:{.5f,1.f}){
        float x=i/1024.f;
        // Plane intercept o+x/2 at half the segment. Endpoints exactly
        // on an edge or at t_hi must fall back.
        float t=std::fabs(o+x/2);
        int b=t==w?-1:int(t>w);
        data.insert(data.end(),{w,o,x,hi});
        expected.insert(expected.end(),{b,5,int(hi>.5f),b,0,b,3,1});
    }
    std::vector<int> actual(expected.size(),-2);
    for(lane=0;lane<data.size()/4;lane++)contacts(data.data(),actual.data());
    assert(actual==expected);
    printf("CPU passed %u cases\n",lane);
#ifdef OPENCL_TEST
    gpu(data,expected);
#endif
}
