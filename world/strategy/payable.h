        // One full moment followed by one spare and four 256-row
        // byte tables per word. The first 256 slots are reserved.
        std::vector<float4> v(257+1025*W);
        for(unsigned j=0;j<N;j++){
            float4 t={1,float(x[j]),float(y[j]),float((j+.5)/N)};
            v[0]+=t;
            unsigned k=257+1025*(j/32)+256*((j%32)/8);
            for(unsigned i=0;i<256;i++)if(i&(1u<<(j%8)))v[k+i]+=t;
        }
        data.insert(data.end(),v.begin(),v.end());
