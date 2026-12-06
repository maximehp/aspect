"""Diagnose sampled false clearances on the actual opaque hardware route."""
from clearance_run import M,np,log,re
def install(e):
    def f(name,x,y):M.edit(e,name,x,y)
    f('beams.metal','struct BeamReader {','struct BeamReader { device atomic_uint *witness;')
    f('beams.metal','BeamReader g={nullptr,atlas,','BeamReader g={nullptr,nullptr,atlas,')
    f('world.metal','BeamReader beams={counts+','BeamReader beams={counts+3*64*8192,counts+')
    f('domain.metal','                clearBin(a,11+tag,actual,yes&&!actual);','''                clearBin(a,11+tag,actual,yes&&!actual);
                if(yes&&!actual){
                    uint at=atomic_fetch_add_explicit(g.witness,1u,memory_order_relaxed);
                    if(at<32){
                        intersector<triangle_data,instancing> z;
                        z.assume_geometry_type(geometry_type::triangle);
                        z.force_opacity(forced_opacity::opaque);
                        auto hit=z.intersect(ray(a.origin,normalize(seg),.0002f,length(seg)-.0004f),scene,255);
                        device float4 *r=reinterpret_cast<device float4*>(g.witness+4)+16*at;
                        ClearCert cert=(tag&1)?firstClear.c:nextClear.c;
                        *reinterpret_cast<device ClearCert*>(r)=cert;
                        r[7]=float4(a.origin,j);r[8]=float4(seg,light);
                        if(hit.type!=intersection_type::none){
                            uint batch=g.starts[hit.instance_id]+hit.geometry_id;
                            uint first=g.b[batch].first+3*hit.primitive_id;
                            for(uint u=0;u<3;u++)r[9+u]=float4(float3(g.v[g.ix[first+u]].p)+g.b[batch].d.offset.xyz,0);
                            r[12]=float4(hit.distance,hit.triangle_barycentric_coord,float(batch));
                        }
                    }
                }'''.replace('normalize(seg)','seg/length(seg)'))
    f('world.mm','        (void)total;',r'''        (void)total;
        auto *w=qc+3*64*8192;
        for(unsigned i=0;i<w[0]&&i<32;i++){
            auto *x=(float*)(w+4)+64*i;
            printf("witness");
            for(unsigned j=0;j<52;j++)printf(" %.9g",x[j]);
            printf("\n");
        }''')
def report(raw):
    for row in re.findall(r'^witness (.*)$',raw,re.M):
        q=np.array(row.split(),float).reshape(-1,4)
        a,v=q[7,:3],q[8,:3];b=a+v
        tri=q[9:12,:3];A,B,C=tri
        log('witness',q.tolist())
        for x,r in zip((a,b),q):
            log('slack',r[3]-np.linalg.norm(x-r[:3]),q[2:6,:3]@x+q[2:6,3])
        if not np.any(tri):continue
        mat=np.stack((v/np.linalg.norm(v),A-B,A-C),axis=1)
        if np.linalg.det(mat)!=0:log('double t,u,v',np.linalg.solve(mat,A-a),'end',np.linalg.norm(v)-.0004)

# The first reported divergence in Kitchen. Nine significant digits
# round-trip the GPU float inputs. Test both states independently.
def kitchen(d):
    import domain_scene,visibility_transfer as transfer
    from clearance_run import run
    domain_scene.prepare(d)
    s=run.load(d/'sphere/scene.json')
    fs=run.load(d/'sphere/frames.json')
    a=np.array([.492846847,.824069023,-.713249981],dtype='f4').astype(float)
    v=np.array([1.21508658,.818794429,.824239314],dtype='f4').astype(float)
    L=np.linalg.norm(v);w=v/L
    target=np.array([[-.434145987,.821772993,-.715550005],
                     [.693316996,.823773026,-.713549972],
                     [-.434145987,.823773026,-.713549972]],dtype='f4')
    for j in (0,6):
        transfer.triangles(d,s,fs[j])
        q=np.fromfile(d/'mesh','<f4').reshape(-1,3,3).astype(float)
        hit=[]
        # Replay mathematical normalization and both rounded directions
        # returned by the separate Metal kernel on M5 Pro.
        for direction in (w,*[np.array([.722775578,.487047285,z],dtype='f4').astype(float)
                              for z in (.490286112,.490286082)]):
            count=0
            for k in range(0,len(q),8192):
                A,B,C=q[k:k+8192].transpose(1,0,2)
                e=B-A;f=C-A;r=a-A;h=np.cross(direction,f);g=np.cross(r,e)
                dot=lambda x,y:np.sum(x*y,axis=1)
                det=dot(e,h)
                with np.errstate(divide='ignore',invalid='ignore'):
                    u=dot(r,h)/det;t=dot(f,g)/det;b=dot(direction,g)/det
                    end=L-.0004 if direction is w else float(np.float32(1.68073952))
                    count+=np.sum((u>=0)&(b>=0)&(u+b<=1)&(t>=float(np.float32(.0002)))&(t<=end))
            hit.append(int(count))
        log('state triangles reportedFaceCopies hits radial',j,len(q),np.all(q==target,axis=(1,2)).sum(),hit,
            np.linalg.norm(a+v-np.array(fs[j]['lights'][1]['position'])))
    uv=np.array([.822402358,.0257921889])
    onFace=target.astype(float).T@np.r_[1-uv.sum(),uv]
    onRay=a+.000325682253*w
    log('reported positions',onFace,onRay,'distance',np.linalg.norm(onFace-onRay))
if __name__=='__main__':
    from clearance_run import scratch
    scratch.managed(kitchen)
