// Read packed triangle corners and an alpha plane from stdin. Axial orthographic depths.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
struct P{float p[8];};
int main(){
    int w,h,n,s;
    float cut;
    if(scanf("%d%d%d%d%f",&w,&h,&n,&s,&cut)!=5||getchar()!='\n')return 1;
    std::vector<unsigned char>a(w*h);
    std::vector<P>v(3*n);
    if(fread(a.data(),1,a.size(),stdin)!=a.size()||fread(v.data(),sizeof(P),v.size(),stdin)!=v.size())return 1;
    auto opacity=[&](float u,float t){
        float x=u*w-.5f,y=t*h-.5f;
        int i=floor(x),j=floor(y);x-=i;y-=j;
        auto f=[&](int p,int q){return a[((q%h+h)%h)*w+(p%w+w)%w]/255.f;};
        return (f(i,j)*(1-x)+f(i+1,j)*x)*(1-y)+(f(i,j+1)*(1-x)+f(i+1,j+1)*x)*y;
    };
    for(int k=0;k<3;k++){
        int i=(k+1)%3,j=(k+2)%3;
        std::vector<std::vector<float>>depth(s*s);
        float x=INFINITY,y=x,u=-x,t=u;
        for(auto &p:v){x=std::min(x,p.p[i]);y=std::min(y,p.p[j]);u=std::max(u,p.p[i]);t=std::max(t,p.p[j]);}
        float scale=s/std::max(u-x,t-y);
        float z0=(v[0].p[k]);
        auto raster=[&](std::vector<std::vector<float>>& depth,int s,float scale,float shear){
        for(int m=0;m<n;m++){
            auto p=v[m*3].p,q=v[m*3+1].p,r=v[m*3+2].p;
            float ax=(p[i]-x-shear*(p[k]-z0))*scale-.5,ay=(p[j]-y)*scale-.5;
            float bx=(q[i]-p[i]-shear*(q[k]-p[k]))*scale,by=(q[j]-p[j])*scale;
            float cx=(r[i]-p[i]-shear*(r[k]-p[k]))*scale,cy=(r[j]-p[j])*scale;
            float det=bx*cy-by*cx;if(!det)continue;
            for(int Y=std::max(0,int(ceil(ay+std::min({0.f,by,cy}))));Y<s&&Y<=ay+std::max({0.f,by,cy});Y++)
            for(int X=std::max(0,int(ceil(ax+std::min({0.f,bx,cx}))));X<s&&X<=ax+std::max({0.f,bx,cx});X++){
                float b=((X-ax)*cy-(Y-ay)*cx)/det,c=(bx*(Y-ay)-by*(X-ax))/det;
                if(b<0||c<0||b+c>1)continue;
                auto g=[&](int d){return p[d]+b*(q[d]-p[d])+c*(r[d]-p[d]);};
                if(opacity(g(6),g(7))>=cut)depth[Y*s+X].push_back(g(k));
            }
        }
        };
        raster(depth,s,scale,0);
        std::vector<int> counts;int above=0,far=0;long long total=0;
        for(auto &d:depth)if(!d.empty()){
            std::sort(d.begin(),d.end());
            int c=1;for(size_t l=1;l<d.size();l++)c+=d[l]-d[l-1]>1e-5f;
            counts.push_back(c);total+=c;above+=c>4;far+=(d.back()-d.front())*scale>1;
        }
        if(counts.empty())continue;
        std::sort(counts.begin(),counts.end());
        printf("axis %d occupied %zu mean %.3f p50 %d p95 %d max %d >4 %d depthSpanOverTexel %d\n",k,counts.size(),double(total)/counts.size(),counts[counts.size()/2],counts[counts.size()*95/100],counts.back(),above,far);

        // Reproject unit cells at fixed depth. Clip source and target to the
        // same chart bounds. Count newly exposed surfaces and false occlusion.
        for(auto test:{std::pair<int,float>(1,0),{1,1},{1,5},{2,1}}){
            int f=test.first,t=s*f;
            float shear=tan(test.second*3.14159265f/180);
            std::vector<std::vector<float>> exact(t*t);
            raster(exact,t,scale*f,shear);
            std::vector<float> ref(t*t,INFINITY);
            for(int i=0;i<t*t;i++)for(float z:exact[i])ref[i]=std::min(ref[i],z);
            for(int cap:{1,4,100000}){
                std::vector<float> approx(t*t,INFINITY);
                for(int i=0;i<s*s;i++){
                    int used=0;float last=-INFINITY;
                    for(float z:depth[i]){
                        if(z-last<=1e-5f)continue;
                        if(++used>cap)break;
                        last=z;
                        int left=int(floor((i%s-shear*(z-z0)*scale)*f+.5f));
                        for(int y=(i/s)*f;y<(i/s+1)*f;y++)for(int x=left;x<left+f;x++)if(x>=0&&x<t)
                            approx[y*t+x]=std::min(approx[y*t+x],z);
                    }
                }
                int miss=0,extra=0,wrong=0,hits=0;
                for(int i=0;i<t*t;i++){
                    if(std::isfinite(ref[i])){
                        hits++;
                        if(!std::isfinite(approx[i]))miss++;
                        else wrong+=fabs(approx[i]-ref[i])*scale*f>1;
                    }else extra+=std::isfinite(approx[i]);
                }
                printf("%d %d %.1f %d hits %d missing %d false %d wrongDepth %d\n",k,t,test.second,cap,hits,miss,extra,wrong);
            }
        }
    }
}
