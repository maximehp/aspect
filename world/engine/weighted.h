#pragma once
// Cube faces in cyclic axes. All integration coefficients are structural.
// The even side keeps every cell inside one octant. See compiler/WEIGHTED.md.
struct WeightedPlan {
    int mode=0,side=4,res=12;
    bool count=false,links=false,receiver=false,any=false,waves=false;
    id<MTLBuffer> table,counts,samples;
    id<MTLComputePipelineState> evaluate,trace;
    struct Entry {float4 direction,weight,interior;};
    static double3 ray(int f,double x,double y){
        int k=f/2;
        double3 p{};p[k]=(f%2)?-1:1;p[(k+1)%3]=x;p[(k+2)%3]=y;
        return p;
    }
    static double3 arc(double3 a,double3 b){
        auto v=cross(a,b);double d=length(v);
        return v*(atan2(d,dot(a,b))/(2*M_PI*d));
    }
    void prepare(id<MTLDevice> dev){
        double start=us();
        // Positive half of the 12-node Gauss-Legendre rule. Integrate the
        // small first moment once. Zeroth moments use exact great-circle arcs.
        constexpr double X[]={.125233408511469,.367831498998180,.587317954286617,
                               .769902674194305,.904117256370475,.981560634246719};
        constexpr double W[]={.249147045813403,.233492536538355,.203167426723066,
                               .160078328543346,.106939325995318,.047175336386512};
        std::vector<Entry> entries;
        double total[6]={};
        for(int f=0;f<6;f++)for(int j=0;j<side;j++){
            double3 prefix{};
            for(int i=0;i<side;i++){
                if(i==side/2)prefix=double3{};
                double r=1./side,x=(2*i+1)*r-1,y=(2*j+1)*r-1;
                auto a=ray(f,x-r,y-r),b=ray(f,x+r,y-r),c=ray(f,x+r,y+r),d=ray(f,x-r,y+r);
                auto w=abs(arc(a,b)+arc(b,c)+arc(c,d)+arc(d,a));
                double3 m{};
                for(int u=0;u<6;u++)for(int v=0;v<6;v++)
                    for(int s:{-1,1})for(int t:{-1,1}){
                        auto p=ray(f,x+r*s*X[u],y+r*t*X[v]);
                        double l=dot(p,p);
                        m+=abs(p)*(s*X[u]*.5*r*r*W[u]*W[v]/(M_PI*l*l));
                    }
                auto n=normalize(ray(f,x,y));
                for(int k=0;k<3;k++)total[2*k+(n[k]<0)]+=w[k];
                auto moment=(mode==2||mode==4)?m-prefix-.5*w:m;
                prefix+=w;
                entries.push_back({v4(simd_float(n)),v4(simd_float((mode==2||mode==4)?prefix:w)),v4(simd_float(moment))});
            }
        }
        for(double q:total)check(fabs(q-1)<1.e-11,@"incomplete projected hemisphere");
        table=[dev newBufferWithBytes:entries.data() length:entries.size()*sizeof(Entry) options:MTLResourceStorageModeShared];
        check(table!=nil,@"weighted table allocation");
        if(waves){
            // Metal IncidentSample has 3 packed float triples, one packed
            // uint triple and two scalar uints. Round probe count to a wave.
            NSUInteger bytes=((res*res*res+31)/32)*32*entries.size()*56;
            samples=[dev newBufferWithLength:bytes options:MTLResourceStorageModePrivate];
            check(samples!=nil,@"angular wave scratch allocation");
            printf("angular_scratch_bytes=%lu\n",bytes);
        }
        if(count){
            counts=[dev newBufferWithLength:10*sizeof(uint32_t) options:MTLResourceStorageModeShared];
            check(counts!=nil,@"weighted counters");
        }
        printf("weighted_mode=%d side=%d resolution=%d table_bytes=%lu table_us=%.3f\n",
            mode,side,res,table.allocatedSize,us()-start);
    }
};
