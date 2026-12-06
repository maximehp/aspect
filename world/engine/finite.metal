// Uniform spherical light with radiant intensity I in every direction.
// Binary blockers only. The source itself has no geometry in the scene.
#ifdef EMITTER_SHARED
inline bool coversSphere(BeamReader g,uint batch,uint tri,float3 origin,float3 centre,float radius){
    device const HitBatch &b=g.b[batch];
    if(b.d.mrc.z>=0)return false;
    uint j=b.first+3*tri;
    float3 shift=b.d.offset.xyz-origin;
    float3 x=float3(g.v[g.ix[j]].p)+shift,y=float3(g.v[g.ix[j+1]].p)+shift,z=float3(g.v[g.ix[j+2]].p)+shift;
    float3 n=cross(y-x,z-x),d=centre-origin;
    float scale=max(1.f,max(length(shift),max(length(d),max(length(x),max(length(y),length(z))))));
    float pad=1e-5f*scale,den=dot(n,x),s=den<0?-1.f:1.f;
    float m=length(n);
    if(!(m>pad*scale&&abs(den)>(.0004f+pad)*m&&s*dot(n,d-x)>(radius+.0004f+pad)*m))return false;
    // Every point of the sphere lies strictly inside the extruded edge planes.
    float3 a=cross(x,y),b1=cross(y,z),c=cross(z,x);
    return all(s*float3(dot(a,d),dot(b1,d),dot(c,d))>
               (radius+pad)*float3(length(a),length(b1),length(c))+pad*scale*scale);
}
#endif

#ifdef AP_TILES
#include "aperture.metal"
#endif
// collective begin
#ifdef ARC_MODE
#define ARC_READER thread BeamReader &
#else
#define ARC_READER BeamReader
#endif
// collective end
#ifdef SOURCE_METHOD
#include "source.metal"
#if SOURCE_METHOD >= 20
#include "domain.metal"
#endif
#endif
inline float3 sphereResponse(instance_acceleration_structure scene,ARC_READER g,bool masked,uint light,
 float3 centre,float radius,float3 intensity,float3 p,float3 N,float3 V,float3 plane,
 float3 diffuse,float3 f0,float aa){
    float3 d=centre-p;
    float d2=dot(d,d),r2=radius*radius;
    // As for Cycles point lights, interior receivers see the far exit.
    float3 front=dot(plane,V)<0?-plane:plane;
    if(dot(N,d)<=-radius||dot(front,d)<-radius*length(front))return 0;
    bool inside=d2<=r2;
    float dist=sqrt(d2),c=sqrt(max(0.f,1-r2/max(d2,r2))),cap=(r2/max(d2,r2))/(1+c);
    float3 k=inside?N:d/dist;
    float s=copysign(1.f,k.z),u=-1/(s+k.z),b=k.x*k.y*u;
    float3 X=float3(1+s*k.x*k.x*u,s*b,-s*k.x),Y=float3(b,s+k.y*k.y*u,-k.y);
    float nv=max(dot(N,V),.001f),gv=sqrt(nv*nv*(1-aa)+aa);
    float3 origin=p+.0003f*N,L=0;
#ifdef SOURCE_METHOD
    SourceCap a={d,N,V,plane,diffuse,f0,k,X,Y,origin,d2,r2,dist,cap,nv,gv,aa,inside};
#ifdef SOURCE_COHERENT
    uint seed=sourceHash(sourceHash(light)+SOURCE_SEED);
#else
    uint seed=sourceHash(as_type<uint>(p.x)^sourceHash(as_type<uint>(p.y))^sourceHash(as_type<uint>(p.z)+light)^SOURCE_SEED);
#endif
    float3 value;
#if SOURCE_METHOD >= 20
    value=domainResponse(scene,g,a,radius,light);
#elif SOURCE_METHOD >= 10
    value=partialSource(scene,g,masked,a,seed,light,centre,radius);
#else
    value=conventionalSource(scene,g,masked,a,seed);
#endif
    return intensity*((inside?1/r2:2/(d2*(1+c)))*invPi)*value;
#else
#ifdef AP_TILES
    uint shape=0;
    float3 clip=0,collective=0;
    // Only smooth, exterior, unclipped-by-horizon BRDFs. This is a
    // heuristic lobe gate, not a perceptual error bound.
    if(aa>=.12f&&r2<.016f*d2&&r2>1e-8f*d2&&dist>radius+.002f&&
       dot(N,d)>radius&&dot(front,d)>radius*length(front)&&nv>.08f){
        shape=apertureShape(g,light,origin,centre,radius,clip);
#ifdef AP_CLASSIFY
        if(shape==3)return 0;
#else
        if(shape==1||shape==2){
            float3 M=shape==1?k:apertureMoment(k,radius/dist,c,clip);
            float projected=dot(N,M);
            if(projected>1e-6f){
#ifdef BEAM_CHECK
                atomic_fetch_add_explicit(g.audit+42+shape,1,memory_order_relaxed);
#endif
                float3 W=normalize(M),H=normalize(V+W);
                float nl=saturate(dot(N,W)),nh=saturate(dot(N,H)),vh=saturate(dot(V,H));
                float den=nh*nh*(aa-1)+1,D=aa/max(den*den,1e-12f);
                float G=.5f/max(nl*gv+nv*sqrt(nl*nl*(1-aa)+aa),1e-7f);
                float3 F=f0+(1-f0)*pow(1-vh,5.f);
                collective=intensity*(projected*invPi/d2)*((1-F)*diffuse+D*G*F);
            }
        }
#ifdef BEAM_CHECK
        atomic_fetch_add_explicit(g.audit+24+shape,1,memory_order_relaxed);
#else
        if(shape)return collective;
#endif
#endif
    }
#endif
#ifdef EMITTER_SHARED
    bool first=length(origin-centre)>radius+.001f,proof=false;
#endif
    #pragma clang loop unroll(disable)
    for(uint j=0;j<EMITTER_COUNT;j++){
        float3 rule=emitterRule[j];
        float q=rule.x*cap;
        // Interior cosine density cancels nl. The near cap outside is uniform in solid angle.
        float sin2=inside?rule.x:q*(2-q);
        float3 w=(inside?sqrt(1-rule.x):1-q)*k+sqrt(sin2)*(rule.y*X+rule.z*Y);
        float nl=saturate(dot(N,w));
        if(nl<=0||dot(plane,V)*dot(plane,w)<0)continue;
        float along=dot(d,w);
        float t=inside?along+sqrt(max(0.f,r2-d2+along*along)):dist*(1-q)-sqrt(max(0.f,r2-d2*sin2));
        float3 seg=t*w-.0003f*N;
        float len=length(seg);
        if(len>.0006f){
            ray path(origin,seg/len,.0002f,len-.0004f);
#ifdef BEAM_CHECK
            atomic_fetch_add_explicit(g.audit+20,1,memory_order_relaxed);
#endif
#ifdef EMITTER_SHARED
            bool known=false,opaque=false;
            if(first){
                first=false;
                intersector<triangle_data,instancing> pick;
                pick.assume_geometry_type(geometry_type::triangle);
                pick.accept_any_intersection(true);
                auto hit=pick.intersect(path,scene,255);
                known=hit.type==intersection_type::none;
                if(!known){
                    uint batch=g.starts[hit.instance_id]+hit.geometry_id;
                    known=opaque=g.b[batch].d.mrc.z<0;
                    proof=coversSphere(g,batch,hit.primitive_id,origin,centre,radius);
                    if(proof){
#ifdef BEAM_CHECK
                        atomic_fetch_add_explicit(g.audit+21,1,memory_order_relaxed);
#else
                        return 0;
#endif
                    }
                }
            }else if(proof){
#ifdef BEAM_CHECK
                atomic_fetch_add_explicit(g.audit+22,1,memory_order_relaxed);
#endif
            }
#endif
            bool blocked;
#ifdef AP_CLASSIFY
            if(shape)blocked=shape==2&&dot(clip,seg)<0;
            else
#endif
            {
#ifdef EMITTER_OPAQUE
                intersector<triangle_data,instancing> anyHit;
                anyHit.assume_geometry_type(geometry_type::triangle);
                anyHit.force_opacity(forced_opacity::opaque);
                anyHit.accept_any_intersection(true);
                blocked=anyHit.intersect(path,scene,255).type!=intersection_type::none;
#elif defined(EMITTER_SHARED) && !defined(BEAM_CHECK)
                blocked=known?opaque:beamBlocked(scene,g,path,masked);
#else
                blocked=beamBlocked(scene,g,path,masked);
#endif
            }
#if defined(EMITTER_SHARED) && defined(BEAM_CHECK)
            if(proof&&!blocked)atomic_fetch_add_explicit(g.audit+23,1,memory_order_relaxed);
#endif
#if defined(AP_TILES) && defined(BEAM_CHECK)
            if(shape){
                atomic_fetch_add_explicit(g.audit+27+shape,1,memory_order_relaxed);
                bool predicted=shape==3||(shape==2&&dot(clip,seg)<0);
                if(predicted!=blocked)atomic_fetch_add_explicit(g.audit+31,1,memory_order_relaxed);
                if(shape==2&&(dot(clip,w)<0)!=predicted)atomic_fetch_add_explicit(g.audit+32,1,memory_order_relaxed);
            }
#endif
            if(blocked)continue;
        }
        float3 H=normalize(V+w);
        float nh=saturate(dot(N,H)),vh=saturate(dot(V,H));
        float den=nh*nh*(aa-1)+1;
        float D=aa/max(den*den,1e-12f);
        float G=.5f/max(nl*gv+nv*sqrt(nl*nl*(1-aa)+aa),1e-7f);
        float3 F=f0+(1-f0)*pow(1-vh,5.f);
        L+=(inside?1.f:nl)*((1-F)*diffuse+D*G*F);
    }
#if defined(AP_TILES) && defined(BEAM_CHECK)
    if(shape)return collective;
#endif
    // Solid angle times I/(pi*r²) times the BRDF's 1/pi.
    return intensity*((inside?1/r2:2/(d2*(1+c)))*invPi/EMITTER_COUNT)*L;
#endif
}
