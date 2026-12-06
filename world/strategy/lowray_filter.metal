struct LowPast {packed_float3 p;uint owner;packed_float3 value;float age;};
constant int2 taps[]={
 int2(0),int2(-1,0),int2(1,0),int2(0,-1),int2(0,1),
 int2(-1,-1),int2(1,-1),int2(-1,1),int2(1,1),
 int2(-3,0),int2(3,0),int2(0,-3),int2(0,3)
};
// Normalized visible area on one side of a chord of a unit disk.
inline float lowCDF(float d){
    float t=clamp(d,-1.f,1.f);
    return (acos(t)-t*sqrt(saturate(1-t*t)))*0.31830988618f;
}
inline float lowVisibility(float d,float2 axis,uint x,uint y,uint salt){
    if(abs(d)>=1)return d<0?1.f:0.f;
#if EMITTER_COUNT <= 4
    uint2 off=uint2(x*0xc13fa9a9u+y*0x91e10da5u,y*0xc13fa9a9u-x*0x91e10da5u)+uint2(salt,sourceHash(salt));
    float2 shift=float2(off>>9)*0x1p-23f;
    float n=0;
    for(uint j=0;j<EMITTER_COUNT;j++){
        float2 t=fract(shift+float2((float(j)+.5f)/float(EMITTER_COUNT),float(j)*.38196601125f));
        float2 v=sqrt(t.x)*float2(cospi(2*t.y),sinpi(2*t.y));
        n+=float(d+dot(axis,v)<0);
    }
    return n/float(EMITTER_COUNT);
#else
    return lowCDF(d);
#endif
}
LOW_HEAD
    uint id=xy.x+3840*xy.y,face=owner.read(xy).x;
    if(!face){
#if LR_HISTORY
        next[id]={};
#endif
        return;
    }
    ExecPoint c=points[id];
    float3 cp=c.p;
    float z=dot(cp-a.eye.xyz,a.forward.xyz);
    float scale=max(1e-6f,2*z*length(a.right.xyz)/3840.f);
    device const LowObs *o=reinterpret_cast<device const LowObs *>(visible);
    float3 direct=0,lo=0,hi=0;
    float age=1;
    for(uint light=0;light<uint(a.lightCount);++light){
        LowObs here=o[2*id+light];
        float3 full=float3(here.all.xyz);
        if(!any(full>0))continue;
        float3 d=a.light[light].xyz-cp;
        float d2=dot(d,d),r2=a.lampOptions[light].w*a.lampOptions[light].w;
        float k=d2<=r2?1/r2:2/(d2*(1+sqrt(max(0.f,1-r2/d2))));
        float3 scaleL=a.power[light].xyz*(invPi*k)*full;
        float3 val=0,minVal=1,maxVal=0;
        float denom=0;
#if LR_EDGE
        float4 cut=0;
        float score=0,angle=0;
        for(uint j=0;j<9;j++){
            uint2 q=uint2(int2(xy)+taps[j]);
            if(any(q>=uint2(3840,2160))||!owner.read(q).x)continue;
            uint b=q.x+3840*q.y;
            LowObs r=o[2*b+light];
            float4 plane=r.cut;
            float3 delta=cp-float3(points[b].p);
            if(dot(delta,delta)>256*scale*scale)continue;
            plane.w+=dot(plane.xyz,delta);
            float slope=length(plane.xyz)*scale;
            float merit=(j?1.f:1.03f)/(1+abs(plane.w));
            if(slope>0&&abs(plane.w)<1.3f+4*slope&&merit>score){
                cut=plane;score=merit;angle=float(r.all.w);
            }
        }
        float2 axis=float2(cos(angle),sin(angle));
        float pred=0,p2=0,actual=0,crossed=0,bad=0;
        uint salt=sourceHash(0x9e3779b9u*light+uint(a.lampOptions[0].x));
#endif
        for(uint j=0;j<13;j++){
            uint2 q=uint2(int2(xy)+taps[j]);
            if(any(q>=uint2(3840,2160))||!owner.read(q).x)continue;
            uint b=q.x+3840*q.y;
            ExecPoint t=points[b];
            float3 delta=float3(t.p)-cp;
            float align=dot(float3(t.n),float3(c.n));
            float dz=dot(delta,float3(c.plane))/max(length(float3(c.plane))*scale,1e-15f);
            if(j&&(align<.88f||abs(dz)>1.25f||dot(delta,delta)>512*scale*scale))continue;
            LowObs r=o[2*b+light];
            float3 whole=float3(r.all.xyz);
            if(!any(whole>0))continue;
            float3 vis=saturate(float3(r.visible.xyz)/max(whole,float3(1.e-9f)));
            float weight=(j==0?1.f:j<5?.8f:j<9?.65f:.33f)*saturate(8*(align-.875f))/(1+dz*dz*3);
            val+=weight*vis;denom+=weight;
            minVal=min(minVal,vis);maxVal=max(maxVal,vis);
#if LR_EDGE
            if(score>0){
                float f=lowVisibility(cut.w+dot(cut.xyz,delta),axis,q.x,q.y,salt);
                float seen=float(r.visible.w);
                pred+=weight*f;p2+=weight*f*f;actual+=weight*seen;
                crossed+=weight*f*seen;bad+=weight*abs(f-seen);
            }
#endif
        }
        val/=max(denom,1.e-10f);
#if LR_EDGE
        if(score>0&&denom>0){
            pred/=denom;actual/=denom;bad/=denom;
            float var=max(0.f,p2/denom-pred*pred),cov=crossed/denom-pred*actual;
            float gain=LR_FIT?saturate((cov+.025f*(1-bad))/(var+.025f+.16f*bad)):1.f;
            val=saturate(val+gain*(lowCDF(cut.w)-pred));
        }
#endif
        // More samples reduce the need for spatial transfer. Preserve the
        // exact observed high-frequency response as the budget increases.
        float own=1.f-1.f/(1.f+float(EMITTER_COUNT-1)/20.f);
        val=mix(val,saturate(float3(here.visible.xyz)/max(full,float3(1.e-9f))),own);
        direct+=scaleL*val;
        lo+=scaleL*min(minVal,val);hi+=scaleL*max(maxVal,val);
    }
#if LR_HISTORY
    if(a.lampOptions[0].x>1){
        float3 d=cp-old.eye.xyz;
        float z0=dot(d,old.forward.xyz);
        float2 uv=float2(dot(d,old.right.xyz)/length_squared(old.right.xyz),-dot(d,old.up.xyz)/length_squared(old.up.xyz));
        float2 f=(uv/max(z0,1e-8f)+1)*float2(1920,1080);
        if(z0>0&&all(f>=0)&&all(f<float2(3840,2160))){
            uint2 b=uint2(f);
            LowPast prior=previous[b.x+3840*b.y];
            if(prior.owner==face&&distance(cp,float3(prior.p))<2*scale){
                age=min(5.f,prior.age+1);
                direct=mix(clamp(float3(prior.value),lo,hi),direct,max(.3f,1/age));
            }
        }
    }
    next[id]=LowPast{cp,face,direct,age};
#endif
    dst.write(float4(opticalDisplay(float3(c.base)+direct),1),xy);
}
