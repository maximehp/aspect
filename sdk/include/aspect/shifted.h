// Include after contact.h. Use a single compiled face for different
// origins. Reassociate the edge products to share one origin/direction
// cross per segment. Same obligations, independent float rounding.
#ifndef ASPECT_SHIFTED_H
#define ASPECT_SHIFTED_H
inline int aspect_shifted(AspectFace f,float3 origin,float3 d,float lo,float hi,float margin) {
    float3 x=origin-f.a,w=cross(x,d);
    float h=-dot(x,f.n),s=h<0?-1.f:1.f;
    float z=s*dot(f.n,d),u=-s*dot(f.f,w),v=s*dot(f.e,w);
    float pad=margin*(length(x)+length(f.e)+length(f.f)+margin)*length(d);
    float trim=margin*length(f.n);
    return margin>0 && trim>0 && lo>=0 && hi>lo &&
           u>pad && v>pad && z-u-v>pad &&
           fabs(h)>lo*z+trim && fabs(h)+trim<hi*z;
}
#endif
