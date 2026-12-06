// Independent polar quadrature. Integrate accepted azimuth intervals at
// fixed z, without evaluating either boundary arc of the closed formula.
#include <cassert>
#include <algorithm>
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
using std::sqrt;using std::fabs;using std::atan2;
#include <aspect/lens.h>
#include "lens.cl"

static double scalar(int x){float f;std::memcpy(&f,&x,4);return f;}
int main(){
    std::vector<float> in;
    std::vector<double> ref;
    for(float t:{0.f,1.e-8f,.0001f,.02f,.37f,.75f,.999f,1.f})
    for(int j=-40;j<=40;j++){
        float g=std::clamp(j*std::sqrt(t)/32.f,-1.f,1.f);
        float h=std::sqrt(std::max(0.f,1.f-g*g));
        in.insert(in.end(),{t,h,0.f,g});
        // Subdivide at ring tangency. Uniform angular samples near the
        // transition converge poorly, so square the distance to that end.
        double width=t/(1+std::sqrt(1.-t));
        double norm=std::hypot(double(h),double(g));
        double cut=std::min(width,(double(g)*g)/(norm*(norm+h)));
        double x=0,z=g>=0?cut*(2-cut):0.,area=g>=0?cut:0.;
        constexpr int N=8192;
        if(width>cut&&h>0)for(int i=0;i<N;i++){
            double u=(i+.5)/N,v=cut+(width-cut)*u*u;
            double w=1-v,r=std::sqrt(v*(2-v));
            double a=std::acos(std::clamp(-g*w/(h*r),-1.,1.));
            double step=2*u*(width-cut)/N;
            area+=a*step/M_PI;
            x+=2*r*std::sin(a)*step/M_PI;
            z+=2*w*a*step/M_PI;
        }
        double f=t>0?area/width:1.;
        ref.insert(ref.end(),{x,z,-x,t-z,f,t>0?1.-f:1.});
    }
    auto check=[&](const std::vector<int>& out){
        double peak=0,closure=0,area=0;
        for(unsigned i=0;i<out.size();++i){
            double t=in[4*(i/6)];
            double e=std::abs(scalar(out[i])-ref[i]);
            if(i%6>=4){assert(e<2.e-6);area=std::max(area,e);continue;}
            assert(std::isfinite(e)&&e<=2.e-6*t+1.e-17);
            peak=std::max(peak,e/(t+1.e-30));
            if(i%6<2)closure=std::max(closure,std::abs(scalar(out[i])+scalar(out[i+2])-(i%6?t:0))/(t+1.e-30));
        }
        assert(closure<1.e-6);
        printf("%zu lens cases, peak normalized %.9g, closure %.9g, fraction %.9g\n",in.size()/4,peak,closure,area);
    };
    std::vector<int> out(ref.size());
    for(lane=0;lane<in.size()/4;lane++)contacts(in.data(),out.data());
    check(out);
#ifdef OPENCL_TEST
    std::string src="#define inline static inline\n#define V(x,y,z) ((float3)(x,y,z))\n#define int_bits as_int\n";
#ifdef ASPECT_LENS_POLYNOMIAL
    src+="#define ASPECT_LENS_POLYNOMIAL\n";
#endif
    check(launch(src+read("include/aspect/lens.h")+read("tests/lens.cl"),in,out.size()));
#endif
}
