    // Word-major within a law, one threshold per row. Round inward.
    void bankBuild(std::vector<float4>&data){
        constexpr unsigned N=SURVIVOR_COUNT,W=(N+31)/32;
        double x[N],y[N];
        for(unsigned i=0;i<N;i++){
            double a=2*M_PI*(i+.5)*.6180339887498948482,r=sqrt((i+.5)/N);
            x[i]=r*cos(a);y[i]=r*sin(a);
        }
        std::vector<unsigned> masks((17*4*64+N)*W);
        for(unsigned side=0;side<4;side++)for(int j=0;j<=16;j++){
            double u=(side&1?-1:1)*j/16.,v=(side&2?-1:1)*(16-j)/16.;
            for(int h=-32;h<32;h++)for(unsigned i=0;i<N;i++)
                if(u*x[i]+v*y[i]>h/32.+2e-6)
                    masks[((side*17+j)*64+h+32)*W+i/32]|=1u<<(i%32);
        }
        // Which surviving rays near a proposed site might also be
        // answered by its contact? A scheduling hint only.
        for(unsigned i=0;i<N;i++)for(unsigned j=0;j<N;j++){
            double a=x[i]-x[j],b=y[i]-y[j];
            if(a*a+b*b<.25)masks[(17*4*64+i)*W+j/32]|=1u<<(j%32);
        }
        data[0].y=word(unsigned(data.size()));
        auto start=data.size();
        data.resize(start+(masks.size()+3)/4);
        memcpy(data.data()+start,masks.data(),masks.size()*4);
    }
