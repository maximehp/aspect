// Experimental opaque support. Read CONTACT.md before use. Define the
// vector primitives there first. Override the vertex pointer and fetch
// macros to read a packed host polygon directly.
#ifndef ASPECT_APERTURE_H
#define ASPECT_APERTURE_H
#ifdef __METAL_VERSION__
#define ASPECT_LOCAL thread
#else
#define ASPECT_LOCAL
#endif
#ifndef ASPECT_VERTICES
#define ASPECT_VERTICES ASPECT_LOCAL const float3 *
#define ASPECT_POINT(p,i) ((p)[i])
#endif

typedef struct {float3 edge[4]; unsigned size,truth;} AspectMask;

// Begin with a zero-initialized mask. Each endpoint vector lies in the
// ball (center,radius) relative to origin. Vertices form a planar convex
// opaque polygon, wound consistently. Use a common frame for all lengths.
// Return 3 for a closed domain, 1 for an incorporated or irrelevant face,
// 0 for a declined face. No return value certifies a clear segment.
inline unsigned aspect_subtract(ASPECT_LOCAL AspectMask *m, ASPECT_VERTICES p,
    unsigned n,float3 origin,float3 center,float radius,
    float nearTrim,float farTrim,float pad) {
    if(m->truth==65535u)return 3;
    if(n<3||!(pad>0&&nearTrim>=0&&farTrim>=0&&radius>=0))return 0;
    float3 a=ASPECT_POINT(p,0),x=a-origin;
    float3 normal=cross(ASPECT_POINT(p,1)-a,ASPECT_POINT(p,2)-a);
    float len=length(normal),h=dot(normal,x),s=h<0?-1.f:1.f;
    if(!(len>0))return 0;
    float farSide=s*dot(normal,center-x);
    if(fabs(h)>pad*len&&farSide<-(radius+pad)*len)return 1;
    unsigned start=m->size,count=start,bits=65535u;
#ifdef ASPECT_UNROLL_FOUR
#pragma clang loop unroll_count(4)
#endif
    for(unsigned i=0;i<n;i++){
        float3 b=ASPECT_POINT(p,i+1==n?0:i+1),y=b-origin;
        float3 e=s*cross(x,b-a);
        float l=length(e),t=dot(e,center);
        float eps=pad*(l+(length(x)+length(y))*length(center));
        if(fabs(h)>pad*len&&t < -radius*l-eps)return 1;
        if(!(t>radius*l+eps)){
            if(count<4&&l>0){
#ifdef ASPECT_FIXED_SLOTS
                if(count==0)m->edge[0]=e/l;
                else if(count==1)m->edge[1]=e/l;
                else if(count==2)m->edge[2]=e/l;
                else m->edge[3]=e/l;
#else
                m->edge[count]=e/l;
#endif
                bits&=count==0?0xaaaa:count==1?0xcccc:count==2?0xf0f0:0xff00;
                count++;
            }else count=5;
        }
        a=b;x=y;
    }
    if(!(fabs(h)>(nearTrim+pad)*len&&farSide>(radius+farTrim+pad)*len)||count>4)return 0;
    if(count==start){m->truth=65535u;return 3;}
    if(count==2&&start==1){
        float3 u=m->edge[0],v=m->edge[1];
        if(dot(center,u+v)>radius*length(u+v)+pad){m->truth=65535u;return 3;}
        float d=dot(center,u-v);
        if(fabs(d)>radius*length(u-v)+pad||(u.x==v.x&&u.y==v.y&&u.z==v.z)){
            if(d<0)m->edge[0]=v;
            return 1;
        }
    }
    m->size=count;m->truth|=bits;
    return 1;
}

// Test the original segment. A positive return
// means blocked. Negative means ambiguous. Bits belonging to unused edges have identical truth.
inline int aspect_mask_test(ASPECT_LOCAL const AspectMask *m,float3 segment,float tie) {
    if(m->truth==65535u)return 1;
    unsigned b=0;
    float eps=tie*length(segment);
#ifdef ASPECT_FIXED_SLOTS
#define ASPECT_TEST(j) if(j<m->size){float t=dot(m->edge[j],segment);if(!(fabs(t)>eps))return -1;if(t>0)b|=1u<<j;}
    ASPECT_TEST(0)
    ASPECT_TEST(1)
    ASPECT_TEST(2)
    ASPECT_TEST(3)
#undef ASPECT_TEST
#else
    for(unsigned i=0;i<m->size;i++){
        float t=dot(m->edge[i],segment);
        if(!(fabs(t)>eps))return -1;
        if(t>0)b|=1u<<i;
    }
#endif
    return (m->truth>>b)&1u;
}
#undef ASPECT_POINT
#undef ASPECT_VERTICES
#undef ASPECT_LOCAL
#endif
