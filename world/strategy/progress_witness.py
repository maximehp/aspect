"""Replay L's changing first-writer conflicts on all actual Kitchen triangles."""
import sys
sys.dont_write_bytecode=True
from types import SimpleNamespace
import progress as p,progress_audit as a,visibility_transfer
from progress import np,run,log,M,need,scratch
def count(mesh,o,d,limit):
    n=0
    for i in range(0,len(mesh),16384):
        A,B,C=mesh[i:i+16384].transpose(1,0,2)
        e=B-A;f=C-A;r=o-A;h=np.cross(d,f);g=np.cross(r,e)
        dot=lambda x,y:np.sum(x*y,axis=1)
        den=dot(e,h)
        with np.errstate(divide='ignore',invalid='ignore'):
            u=dot(r,h)/den;v=dot(d,g)/den;t=dot(f,g)/den
            hits=np.flatnonzero((u>=0)&(v>=0)&(u+v<=1)&(t>=float(np.float32(.0002)))&(t<=limit))
            for j in hits[:4]:log('triangle',i+j,'t u v',t[j],u[j],v[j],mesh[i+j].tolist())
            n+=len(hits)
    return int(n)
def main(d):
    k=sys.argv[1] if len(sys.argv)>1 else 'L64'
    need(k in ('L64','O64','P64'),'expected L64, O64 or P64')
    p.prepare(d,SimpleNamespace(scene='second'),[k])
    e=p.exe(d,k).parent
    fields=a.instrument(e)
    mark='            bool admitted=lightAdmits(lit,a.origin,seg);'
    capture='''
            if((g.flatPixel==989*3840+2334&&light==1&&j==22)||
               (admitted&&!bandClear(scene,a.origin,seg))){
                device atomic_uint *slot=g.witness-63+64*65536;
                uint at=atomic_fetch_add_explicit(slot,1u,memory_order_relaxed);
                if(at<64&&len>.0006f){
                    device float4 *z=reinterpret_cast<device float4*>(slot+4)+8*at;
                    z[0]=float4(g.flatPixel%3840,g.flatPixel/3840,light,j);
                    z[1]=float4(a.origin,float(admitted));z[2]=float4(seg,len);
                    z[3]=float4(seg/len,len-.0004f);
                    intersector<triangle_data,instancing> test;
                    test.assume_geometry_type(geometry_type::triangle);
                    test.force_opacity(forced_opacity::opaque);
                    test.accept_any_intersection(true);
                    auto hit=test.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255);
                    if(hit.type!=intersection_type::none){
                        uint batch=g.starts[hit.instance_id]+hit.geometry_id;
                        uint first=g.b[batch].first+3*hit.primitive_id;
                        z[4]=float4(hit.distance,hit.triangle_barycentric_coord,float(batch));
                        for(uint t=0;t<3;t++)z[5+t]=float4(float3(g.v[g.ix[first+t]].p)+g.b[batch].d.offset.xyz,0);
                    }
                }
            }'''
    if k!='L64':
        run.put(d/'track.json',a.dynamic(run.load(d/'track.json')))
        mark='bool clear=bandClear(scene,a.origin,s);'
        capture='{float3 seg=s;float len=length(s);bool admitted=now==3&&clear;\nif(admitted){'+capture.split('(admitted&&!bandClear(scene,a.origin,seg))){')[1]+'}'
        capture=capture.replace('                    intersector', '''                    z[4]=float4(shape,prior,m.size,m.truth);
                    z[5]=float4(dot(m.edge[0],seg),dot(m.edge[1],seg),dot(m.edge[2],seg),dot(m.edge[3],seg));
                    z[6]=float4(owner.n,owner.reserved.x,owner.reserved.y&0x7fffffffu,owner.reserved.z);
                    z[7]=float4(then,float(older),a.dist,a.r2);
                    intersector''')
    M.edit(e,'domain.metal',mark,mark+capture)
    M.edit(e,'world.mm','        printf("events");',r'''        auto *w=qc+64*65536;
        check(w[0]<=64,@"witness overflow");
        for(unsigned i=0;i<w[0];i++){
            printf("conflict %u",index);
            for(unsigned j=0;j<32;j++)printf(" %.9g",((float*)(w+4))[32*i+j]);
            printf("\n");
        }
        printf("events");''')
    a.pa.build(e)
    raw=a.invoke(d,e,k,4 if k=='L64' else 30,'verify')
    frames=run.load(d/'track.json')
    for i,row in enumerate(x for x in raw.splitlines() if x.startswith('events ')):
        conflicts={k:int(x) for k,x in zip(fields,row.split()[1:]) if k.startswith('false') and int(x)}
        if conflicts:log('disagreements',i,conflicts)
    for line in raw.splitlines():
        if not line.startswith('conflict '):continue
        _,idx,*data=line.split()
        z=np.array(data,dtype='f4').astype(float).reshape(8,4)
        o=z[1,:3];v=z[2,:3];w=z[3,:3]
        visibility_transfer.triangles(d,run.load(d/'sphere/scene.json'),frames[int(idx)])
        q=np.fromfile(d/'mesh','<f4').reshape(-1,3,3).astype(float)
        L=np.linalg.norm(v)
        totals=[count(q,o,v/L,L-.0004),count(q,o,w,z[3,3])]
        log(line,'triangles',len(q),'mathematical and stored GPU direction hits',totals)
        if k=='L64' and z[4,0]:
            A,B,C=z[5:,:3]
            mat=np.stack([w,A-B,A-C],axis=1)
            if np.linalg.det(mat)!=0:log('double reported-triangle t,u,v',np.linalg.solve(mat,A-o))
if __name__=='__main__':scratch.managed(main)
