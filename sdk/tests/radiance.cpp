// Independent integration by midpoint quadrature in cos(theta), azimuth.
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <fstream>
#include <vector>
#ifdef OPENCL_TEST
#include "test_opencl.h"
#endif
using float3=float __attribute__((ext_vector_type(3)));
#define V(x,y,z) float3{float(x),float(y),float(z)}
inline float dot(float3 a,float3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static unsigned lane;
inline unsigned get_global_id(int){return lane;}
inline int int_bits(float f){int x;std::memcpy(&x,&f,4);return x;}
using std::sqrt;
#include <aspect/radiance.h>
#include "radiance.cl"
int main(){
    std::vector<float> in;
    std::vector<double> ref;
    for(float x:{0.f,1.e-8f,.001f,.22f,.75f,.9999f,1.f})
    for(float y:{-.8f,0.f,.25f,1.f})
    for(float gain:{0.f,1.f,2.f,8.f}){
        in.insert(in.end(),{x,y,gain,3.f});
        double h=1-std::sqrt(1.-x),a=0,b=0,d=0,w=2*h/(512*16);
        for(int i=0;i<512;i++)for(int j=0;j<16;j++){
            double z=1-h*(i+.5)/512;
            double t=std::sqrt(1-z*z)*std::cos(2*M_PI*(j+.5)/16);
            double u=.3*t+y*z,v=-.7*t+.4*z;
            a+=w;b+=w*u;d+=w*u*v;
        }
        ref.insert(ref.end(),{a,b,d,3*b*(1-gain)});
    }
    auto check=[&](const std::vector<int>& out){
        for(unsigned i=0;i<out.size();++i){
            float v;std::memcpy(&v,&out[i],4);
            double scale=in[i&~3u]*(i%4==3?24.:1.);
            assert(std::abs(v-ref[i])<1.e-14+2.e-6*scale);
        }
    };
    std::vector<int> out(in.size());
    for(lane=0;lane<in.size()/4;lane++)contacts(in.data(),out.data());
    check(out);
#ifdef OPENCL_TEST
    std::string src="#define inline static inline\n#define V(x,y,z) ((float3)(x,y,z))\n#define int_bits as_int\n"+read("include/aspect/radiance.h")+read("tests/radiance.cl");
    check(launch(src,in,out.size()));
#endif
    printf("%zu angular cases passed\n",in.size()/4);
}
