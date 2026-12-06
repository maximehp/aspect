    if(lit>0&&lit<=4){
        for(uint j=0;j<lit;j++){
            uint f=clearWhy(q,a.origin,a.origin+opens[j]);
            clearBin(a,f?43+ctz(f):42,j>0);
        }
        ClearCert c=clearTrace(atlas,a.origin,a.origin+opens[0],4096);
        bool done=c.info.x==1;
        clearBin(a,49+(done?0:c.info.x==3?1:2),c.info.w,c.info.w>512);
        if(c.info.x==3){
            device const float4 *p0=reinterpret_cast<device const float4*>(atlas)+2*atlas[7];
            device const float4 *f0=p0+c.info.y;
            float3 n0=normalize(cross(f0[1].xyz-f0[0].xyz,f0[2].xyz-f0[0].xyz));
            float3 d=a.origin-f0[0].xyz-p0[c.info.z].xyz;
            clearBin(a,56,abs(dot(n0,d))<.001f,abs(dot(n0,d+opens[0]))<.001f);
        }
        for(uint j=0;j<lit;j++){
            float3 x=a.origin+opens[j];
            if(!done)continue;
            bool full=clearAccept(c,a.origin,x,0),planes=true;
            for(uint u=0;u<4;u++)planes&=clearGap(c.plane[u],x)>0;
            if(j>0){
                bool exact=clearFull(x,atlas,a.origin,a.origin+opens[0],4096,0,0).info.x==1;
                clearBin(a,63,exact,full&&!exact);
            }
            clearBin(a,52+uint(j>0),full,planes&&!full);
            if(c.info.w<=512)clearBin(a,54+uint(j>0),full,planes&&!full);
        }
    }
