"""Uniform hash sample of launches, classify true queried mixed support separately."""
from reach_compile import *
def probe(e):
    count(e)
    M.edit(e,D,'    if(shape==3){a.count+=3*detail;',r'''
    if(group==13){
        device const float4 *b=reinterpret_cast<device const float4 *>(g.atlas);
        uint i=g.domainId?g.domainId-1:0,base=as_type<uint>(b[0].x);
        uint n=reinterpret_cast<device const DomainCell*>(b+base+2*tiles)[light*tiles+i].n;
        uint j=g.domainId?min(n,30u):31;
        atomic_fetch_add_explicit(a.count+3*(4000+j)+1,1u,memory_order_relaxed);
        atomic_fetch_add_explicit(a.count+3*(4032+min(m.why,63u))+1,1u,memory_order_relaxed);
    }
    uint seed=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^sourceHash(as_type<uint>(a.origin.z)+light));
    if((seed&127)==0){
        uint open=0,bad=0,claimed=0,material=0;
        for(uint j=0;j<256;j++){
            float2 uv=sourceSite(j,256,sourceHash(seed+915119u));
            float phi=uv.y*(2*M_PI_F);
            float3 w,v=sourceSegment(a,uv.x,sqrt(uv.x)*(cos(phi)*a.X+sin(phi)*a.Y),w);
            bool visible=true;
            float len=length(v);
            if(len>.0006f){
                intersector<triangle_data,instancing> z;
                z.assume_geometry_type(geometry_type::triangle);
                z.force_opacity(forced_opacity::opaque);z.accept_any_intersection(true);
                visible=z.intersect(ray(a.origin,v/len,.0002f,len-.0004f),scene,255).type==intersection_type::none;
            }
            open+=visible;
            uint st=sampleSupport(shape,m,v);
            if(st){claimed++;bad+=visible!=(st!=3);}
            material+=visible&&dot(a.N,w)>0&&dot(a.plane,a.V)*dot(a.plane,w)>=0;
        }
        uint idx=3600+24*group+12*uint(gate==0)+(open==0?0:open==256?1:open<5?2:3);
        device atomic_uint *c=a.count+3*idx;
        atomic_fetch_add_explicit(c+1,1u,memory_order_relaxed);
        atomic_fetch_add_explicit(c,bad,memory_order_relaxed);
        atomic_fetch_add_explicit(c+2,claimed,memory_order_relaxed);
        if(material>0&&material<256)atomic_fetch_add_explicit(c+13,1u,memory_order_relaxed);
    }
    if(shape==3){a.count+=3*detail;''')
def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=('town','second'));p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    p.add_argument('--variants',nargs='+',default=['o'])
    a=p.parse_args()
    M.setup(d,a.scene,['N64'],a.src)
    f=run.load(d/'track.json');run.put(d/'pair.json',[f[0],f[6]])
    for v in a.variants:
        e=d/('test'+v);shutil.copytree(d/'engine',e)
        patch(e,v);probe(e)
        for i,frame in zip([0,6],launch(d,e,'probe'+v).split('end_buckets')):
            for line in re.findall(r'^bucket (.*)$',frame,re.M):
                k,n,b,c=map(int,line.split())
                if k>=3600:log('probe',a.scene,v,i,k,n,b,c)
if __name__=='__main__':sys.exit(scratch.managed(main))
