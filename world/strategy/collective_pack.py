"""Sponza execution ablation. Reconstruct the spherical frame per workgroup."""
from moment import edit
import persistent

def install(path):
    edit(path,'collective.h','320ull*arcs.limit','160ull*arcs.limit')
    p=path/'collective.metal'
    s=p.read_text()
    s=s[:s.index('struct ArcJob {')]+'''struct ArcJob {
    packed_float3 d,N,V,plane,diffuse,f0,origin;
    float aa;
    packed_float3 edge[4];
    uint flags,previous,pixel;
    packed_float3 base;
};
static_assert(sizeof(ArcJob)==160,"packed record");
'''+s[s.index('constant uint noArc='):]
    s=s[:s.index('    job.a=a;')]+'''    job.d=packed_float3(a.d);job.N=packed_float3(a.N);job.V=packed_float3(a.V);
    job.plane=packed_float3(a.plane);job.diffuse=packed_float3(a.diffuse);job.f0=packed_float3(a.f0);
    job.origin=packed_float3(a.origin);job.aa=a.aa;
    for(uint i=0;i<4;i++)job.edge[i]=packed_float3(m.edge[i]);
    job.flags=(m.truth&65535u)|(m.size<<16)|(light<<20);job.previous=g.arcTail;
    job.pixel=noArc;g.arcTail=slot;
'''+s[s.index('    return true;',s.index('    job.a=a;')):]
    s=s.replace('head.base=float4(L,0);head.pixel=pixel;',
                'head.base=packed_float3(L);head.pixel=(pixel.y<<16)|pixel.x;')
    s=s.replace('uint2 pixel=jobs[i].pixel;\n    if(pixel.x==noArc)return;',
                'uint xy=jobs[i].pixel;if(xy==noArc)return;\n    uint2 pixel=uint2(xy&65535u,xy>>16);')
    s=s.replace('jobs[i].base.xyz','float3(jobs[i].base)')
    s=s.replace('    SourceCap a=job.a;', '''    uint light=job.flags>>20;
    DomainMask m={};
    m.size=(job.flags>>16)&15u;m.truth=job.flags&65535u;
    for(uint i=0;i<4;i++)m.edge[i]=float3(job.edge[i]);
    float3 d=job.d,N=job.N,V=job.V;
    float radius=f.lampOptions[light].w,aa=job.aa;
    float d2=dot(d,d),r2=radius*radius,dist=sqrt(d2);
    float c=sqrt(max(0.f,1-r2/max(d2,r2))),cap=(r2/max(d2,r2))/(1+c);
    float3 k=d/dist;
    float s=copysign(1.f,k.z),u=-1/(s+k.z),b=k.x*k.y*u;
    float3 X=float3(1+s*k.x*k.x*u,s*b,-s*k.x),Y=float3(b,s+k.y*k.y*u,-k.y);
    float nv=max(dot(N,V),.001f),gv=sqrt(nv*nv*(1-aa)+aa);
    SourceCap a={d,N,V,float3(job.plane),float3(job.diffuse),float3(job.f0),k,X,Y,float3(job.origin),d2,r2,dist,cap,nv,gv,aa,false};''')
    p.write_text(s.replace('job.light','light').replace('job.mask','m'))
    persistent.host(path/'world')
