"""Compiled opaque aperture diagnostics on two public moving packets."""
import sys
sys.dont_write_bytecode=True
from finite import np,math,json,run,need,prepare,log,subprocess,comparison,scratch,re,argparse,Path
import aperture_replay,domain_scene

def options(m,n):
    flags=f'--hard-rays --ordered-landings --bypass --camera-owner --emitter-opaque --emitter-samples {n}'
    if m>=0:flags+=' --emitter-aperture'
    if m>0:flags+=f' --emitter-method {m}'
    return flags

def pairs(edit):
    # Scratch-only follow-through. Preserve every primary benchmark binary.
    edit('world.mm','sourceMethod<=24','sourceMethod<=25')
    edit('domain.metal','#if SOURCE_METHOD>=24','#if SOURCE_METHOD==24')
    edit('domain_tile.metal','#if SOURCE_METHOD>=24','#if SOURCE_METHOD==24')
    edit('domain_tile.metal','kernel void domainCells(',r'''
struct MovingSide {float3 n,edge,gradient;};
inline MovingSide movingSide(device const float4 *p,uint4 key,float3 o,float3 D){
    uint i=key.z&15,n=as_type<uint>(p[key.x].w);
    float3 a=p[key.x+i].xyz+p[key.y].xyz-o;
    float3 e=p[key.x+((i+1)%n)].xyz-p[key.x+i].xyz;
    float3 v=cross(a,e);
    float scale=(key.z>=32?-1.f:1.f)/max(1e-15f,length(v));
    return {v*scale,e*scale,cross(D-a,e)*scale};
}
inline float rangeBound(float3 n,float3 edge,float3 gradient,float3 B,float r,float pad){
    return dot(abs(gradient),B)+r*(length(n)+length(edge)*length(B))+
           8*pad*(1+length(gradient)+r*length(edge));
}
kernel void domainCells(''')
    edit('domain_tile.metal','    cell.n=11;', '    cell.n=11;cell.reserved=0;')
    edit('domain_tile.metal','                cell.edge[count++]=uint4(ptr,group,k,0);',r'''
                uint4 key=uint4(ptr,group,k,0);
                bool hidden=false;
                if(k>=16){
                    MovingSide u=movingSide(p,key,o,D);
                    for(uint j=0;j<count;){
                        if(cell.edge[j].z<16){j++;continue;}
                        cell.reserved.x++;
                        MovingSide v=movingSide(p,cell.edge[j],o,D);
                        if(dot(u.n+v.n,D)>rangeBound(u.n+v.n,u.edge+v.edge,u.gradient+v.gradient,B,r,pad)){
                            cell.reserved.z++;cell.n=12;return;
                        }
                        float value=dot(u.n-v.n,D);
                        float bound=rangeBound(u.n-v.n,u.edge-v.edge,u.gradient-v.gradient,B,r,pad);
                        if(value>bound){cell.reserved.y++;cell.edge[j]=cell.edge[--count];continue;}
                        if(value< -bound){cell.reserved.y++;hidden=true;break;}
                        j++;
                    }
                }
                if(!hidden)cell.edge[count++]=key;''')

def replay(edit):
    # The subset uses first 16 x 16 of each 32 x 32 primary block.
    edit('finite.metal','    float3 L=0;\n    if(s[0]', '''#if SOURCE_METHOD>=23
    g.domainId=1+2*(pos.x/16)+480*(pos.y/16);
#endif
    float3 L=0;
    if(s[0]''')
    edit('world.mm','if(rebuild)beams.apertureFrame(cb,a,batches,vertices,indices);',
         'if(rebuild){beams.apertureFrame(cb,a,batches,vertices,indices);beams.domain.buildCells(cb,a,z,beams.atlas);}')
    edit('world.mm','if(identify)dz.storeAction','if(identify||resolve)dz.storeAction')
    # Separately time tile discovery. Never add this to the rebuilt operation.
    edit('world.mm','        engine.replay(false);',"""        if(engine.beams.domain.cells){
            auto prep=[engine.queue commandBuffer];
            engine.beams.domain.buildCells(prep,engine.a,engine.z,engine.beams.atlas);
            [prep commit];[prep waitUntilCompleted];check(prep.status==MTLCommandBufferStatusCompleted,@"tile replay");
            printf("cells %.6f\\n",(prep.GPUEndTime-prep.GPUStartTime)*1e3);
        }
        engine.replay(false);""")
    edit('world.mm','if(beams.domain.top)beams.domain.bind(beams.atlas,batches);',
         'if(beams.domain.top){double start=us();beams.domain.bind(beams.atlas,batches);printf("bind %.6f\\n",us()-start);}')

def counts(edit):
    replay(edit)
    edit('domain_tile.metal','    uint n=cell.n;',"""    uint n=cell.n;
#if SOURCE_METHOD==25
    if(g.stats)for(uint k=0;k<3;k++)if(cell.reserved[k])atomic_fetch_add_explicit(g.stats+32+k,1,memory_order_relaxed);
#endif""")
    edit('beams.metal','device float4 *record;', 'device atomic_uint *stats;device float4 *record;')
    edit('world.metal','BeamReader beams={slot,','BeamReader beams={nullptr,slot,')
    edit('finite.metal','BeamReader g={nullptr,table','BeamReader g={reinterpret_cast<device atomic_uint*>(out+1920*1088-12),nullptr,table')
    edit('finite.metal','    if(s[0].w!=0)','    if(i>=1920*1088-12||((i*2654435761u)>>28)!=0)return;\n    if(s[0].w!=0)')
    edit('world.mm','        if(rebuild){beams.apertureFrame','''        if(rebuild)return;
        memset((float4*)colors.contents+1920*1088-12,0,192);
        if(rebuild){beams.apertureFrame''')
    edit('world.mm','auto p=(float4*)colors.contents;','''auto p=(float4*)colors.contents;
        auto hist=(unsigned*)(p+1920*1088-12);printf("audit");for(int j=0;j<48;j++)printf(" %u",hist[j]);puts("");''')
    edit('domain_tile.metal','    if(n==12)return 3;',"""    if(g.stats&&(n>=16||n==11||n==13))atomic_fetch_add_explicit(g.stats+((n==13||n==26)?22:23),1,memory_order_relaxed);
    if(n==12)return 3;""")
    edit('domain.metal','    // Instrumentation hook.',r'''
    if(g.stats!=nullptr){
        #define COUNT(k,n) atomic_fetch_add_explicit(g.stats+(k),n,memory_order_relaxed)
        COUNT(shape,1);if(shape==2)COUNT(4+m.size,1);
        uint lit=0,dark=0,wrong=0,overlap=0,covered=0;
        uint3 ids[4];float4 planes[4];uint groups[4];uint tri=0,patch=0;
        uint3 first=uint3(-1);bool sameTriangle=true,sameInstance=true;
        for(uint j=0;j<EMITTER_COUNT;j++){
            float3 rule=emitterRule[j],w;
            float3 seg=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
            if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)continue;
            float len=length(seg);if(len<=.0006f)continue;
            intersector<triangle_data,instancing> pick;
            pick.assume_geometry_type(geometry_type::triangle);
            pick.force_opacity(forced_opacity::opaque);pick.accept_any_intersection(true);
            bool b=pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none;
            if(b){
                dark++;
                // Separate nearest observation, with hardware tie policy.
                // Binary audit still uses the production any-hit query.
                intersector<triangle_data,instancing> nearest;
                nearest.assume_geometry_type(geometry_type::triangle);
                nearest.force_opacity(forced_opacity::opaque);
                auto h=nearest.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255);
                if(h.type==intersection_type::none)COUNT(31,1);
                uint3 id=uint3(h.instance_id,h.geometry_id,h.primitive_id);
                if(h.type!=intersection_type::none&&!shape){
                    bool unique=true;
                    for(uint k=0;k<min(tri,4u);k++)unique=unique&&any(id!=ids[k]);
                    if(unique){if(tri<4)ids[tri]=id;tri++;}
                    if(patch<=4){
                        uint batch=g.starts[id.x]+id.y,idx=g.b[batch].first+3*id.z;
                        float3 x=float3(g.v[g.ix[idx]].p);
                        float3 y=float3(g.v[g.ix[idx+1]].p),z=float3(g.v[g.ix[idx+2]].p);
                        float3 normal=normalize(cross(y-x,z-x));
                        bool found=false;
                        for(uint k=0;k<patch;k++)found=found||(groups[k]==id.x&&
                             abs(dot(normal,planes[k].xyz))>=.999999f&&
                             abs(dot(planes[k].xyz,x)-planes[k].w)<=.0001f);
                        if(!found){if(patch<4){planes[patch]=float4(normal,dot(normal,x));groups[patch]=id.x;}patch++;}
                    }
                }
                if(dark==1)first=id;
                sameTriangle=sameTriangle&&all(id==first);
                sameInstance=sameInstance&&id.x==first.x;
            }else lit++;
            bool predicted=shape==3||(shape==2&&domainDark(m,seg));
#if SOURCE_METHOD==24
            if(!shape&&m.size&&domainDark(m,seg)){COUNT(10,1);covered++;if(!b)wrong++;}
#endif
            if(shape&&predicted!=b)wrong++;
            if(shape==2&&m.truth==0xeeee&&dot(m.edge[0],seg)>=0&&dot(m.edge[1],seg)>=0)overlap++;
        }
        COUNT(9,lit+dark);if(shape)COUNT(10,lit+dark);
        COUNT(11,wrong);COUNT(12,overlap);
        if(lit&&dark){COUNT(13,1);if(shape)COUNT(14,1);}
        if(lit&&dark&&!shape){
            for(uint k=0;k<3;k++){
                if(tri<=(1u<<k)){COUNT(35+k,1);COUNT(38+k,lit+dark);}
                if(patch<=(1u<<k)){COUNT(41+k,1);COUNT(44+k,lit+dark);}
            }
            if(sameTriangle)COUNT(24,1);
            if(sameInstance)COUNT(25,1);
            if(covered)COUNT(26,1);
            COUNT(27,covered);COUNT(28,dark+lit);
#if SOURCE_METHOD>=23
            device const float4 *table=reinterpret_cast<device const float4*>(g.atlas);
            uint base=as_type<uint>(table[0].x),i=g.domainId-1;
            uint n=reinterpret_cast<device const DomainCell*>(table+base+2*tiles)[light*tiles+i].n;
            if(n==13||n==26)COUNT(29,1);
            if(n==11||n>=16&&n!=26)COUNT(30,1);
#endif
        }
        if(strip)COUNT(15,1);
        if(shape==2&&m.size<=2&&(m.size==1||strip)&&smooth&&lit&&dark)COUNT(16,1);
        if(lit&&dark&&lit*8<=EMITTER_COUNT){COUNT(17,1);if(shape)COUNT(18,1);}
        if(shape==1&&smooth)COUNT(19,1);
        if(wrong)COUNT(20,1);
        #undef COUNT
    }''')
    edit('domain.metal','            float3 w=normalize(moment);','''            if(g.stats!=nullptr)atomic_fetch_add_explicit(g.stats+21,1,memory_order_relaxed);
            float3 w=normalize(moment);''')

def acquire(d,e,m,n,tag,states=8):
    log('power',subprocess.check_output(['pmset','-g','batt'],text=True).splitlines()[0])
    s=subprocess.check_output([e,*options(m,n).split(),'--scene',d/'sphere/scene.json','--count',str(states),'--out',d/tag],text=True)
    log(tag,re.findall('domain_compile_us=.*',s),re.findall('maxrss_bytes=.*',s),subprocess.check_output(['pmset','-g','batt'],text=True).splitlines()[0])
    for metric in ('bind','cells'):
        vals=np.array(re.findall(r'^'+metric+r' (\S+)',s,re.M),float)
        if len(vals)>1:log(metric,'mean excluding first',vals[1:].mean())
    if '\naudit ' in s:
        h=np.array([l.split() for l in re.findall(r'^audit (.+)',s,re.M)],int)
        need(len(h)==states,'audit count')
        log('audit total',h.sum(0).tolist())
        need(h[:,31].sum()==0,'unexpected closest miss')
        return h.sum(0)
    else:
        for rebuild in range(1+int(m==0 or m>=23)):
            t=np.array(re.findall(rf'^replay {rebuild} (\S+) (\S+) (\S+)',s,re.M),float)
            need(len(t)==states and np.isfinite(t).all() and (t[:,1]>0).all(),'replay')
            log('rebuild',rebuild,'mean excluding first',t[1:].mean(0),'gpu p95',np.percentile(t[1:,0],95))

def fixture(d):
    from finite import common
    # Camera is between receiver and shutters. Pixel centre exactly on axis.
    gaps=[(-.075,.09),(.057,.06),(.04,-.02),(-.15,.25),(.3,.4)]
    c=math.sqrt(.99);mu=c+(1-c)*(np.arange(262144)+.5)/262144
    t=4*mu-np.sqrt(.16-16*(1-mu*mu));rho=t*np.sqrt(1-mu*mu)*(2-.0003)/(t*mu-.0003)
    F=.04+.96*(1-np.sqrt((1+mu)*.5))**5
    L=20/(math.pi*.16)*(1-c)*mu*(1-F+F*.5/(mu+1))
    ref=[int(common.ref.display(np.mean(L*np.maximum(0,np.arccos(np.clip(lo/rho,-1,1))-
                                                    np.arccos(np.clip(hi/rho,-1,1)))/math.pi))) for lo,hi in gaps]
    log('independent near-endpoint reference codes',ref)
    for split,buried in ((1,False),(8,False),(1,True),(8,True)):
        p=d/f'{split}-{buried}';p.mkdir()
        verts=[];ix=[];draws=[]
        # The third moving blocker stays buried behind the first in projection.
        for obj,(l,h,z) in enumerate([(-1,1,4),(-2,0,2),(0,2,2),(-2,0,2)]):
            start=len(ix)
            for i in range(split):
                y=2*i/split-1
                k=len(verts)
                verts.extend([(x,b,z,0,0,-1,0,0) for x in (l,h) for b in (y,y+2/split)])
                ix.extend(k+j for j in (0,1,2,2,1,3))
            draws.append(dict(first=start,count=len(ix)-start,material=0,object=obj))
        np.array(verts,'<f').tofile(p/'vertices.bin');np.array(ix,'<u4').tofile(p/'indices.bin')
        mat=dict(base=[1]*4,roughness=1,metallic=0,cutoff=-1,emissive=[0]*3)
        if not buried:draws.pop()
        (p/'scene.json').write_text(json.dumps(dict(materials=[mat],draws=draws)))
        fs=[dict(eye=[-.015/3840,.0084375/2160,3.5],forward=[0,0,1],right=[.03,0,0],up=[0,.016875,0],tint=[1]*3,ambient=[0]*3,
                 lights=[dict(position=[0,0,0],radius=.4,power=[10]*3)],offsets=[[0]*3,[lo,0,0],[hi,0,0],[lo-.04,0,0]]) for lo,hi in gaps]
        (p/'frames.json').write_text(json.dumps(fs))
        for m in (-1,21,22,23):
            k=str(m);run.MODES[k]=options(m,16)
            im=run.invoke(d/'engine/world',p,k,len(fs),0,p/k,range(len(fs)))
            values=[int(im[i][1080,1920,0]) for i in range(len(fs))]
            log('split',split,'buried',buried,'method',m,values)
            need(values[2]==0 and values[-1]==0,'closed support')
            if m>0:need(np.max(abs(np.array(values)-ref))<=1,'moving aperture changed')

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['counts','operation','fixture','regression'])
    p.add_argument('--rooms',nargs='+',default=['town','second'])
    p.add_argument('--methods',nargs='+',type=int,default=[20,21,22,23])
    p.add_argument('--counts',nargs='+',type=int,default=[16,64])
    args=p.parse_args()
    need(25 not in args.methods or args.methods==[25], 'run scratch pair ablation separately')
    run.build(d/'engine')
    log('source',comparison.fingerprint(run.files(d/'engine')))
    if args.action=='fixture':return fixture(d)
    def extend(edit):
        if 25 in args.methods:pairs(edit)
        (replay if args.action=='operation' else counts)(edit)
    aperture_replay.install(d/'engine',extend)
    if args.action=='regression':
        prepare(d)
        clean=acquire(d,d/'engine/world',23,16,'fixed',2)
        p=d/'engine/domain_tile.metal'
        s=p.read_text()
        need(s.count('cross(b-a,p[2].xyz-x-a)')==1,'mutant anchor')
        p.write_text(s.replace('cross(b-a,p[2].xyz-x-a)','cross(b-a,p[2].xyz-x)'))
        bug=acquire(d,d/'engine/world',23,16,'mutant',2)
        need(clean[11]==0 and bug[11]>0,'tile plane regression')
        return
    for room in args.rooms:
        root=d/room;root.mkdir()
        (prepare if room=='town' else domain_scene.prepare)(root)
        for n in args.counts:
            for m in args.methods:
                h=acquire(root,d/'engine/world',m,n,f'{room}-{m}-{n}')
                if args.action=='counts':need(h[11]==0,'sampled binary disagreement')
if __name__=='__main__':sys.exit(scratch.managed(main))
