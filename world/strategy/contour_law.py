"""Finite contour diagnostics. Scratch instrumentation is never used for frame comparisons."""
import sys,shutil
sys.dont_write_bytecode=True
from domain_law import (np,math,json,run,need,prepare,log,comparison,scratch,argparse,aperture_replay,
                         domain_scene,options,acquire,replay,counts)

def fixture(d,onlyBuried=False,rotateBuried=False,product=0,marker=True):
    from finite import common
    # Independent cap integral through z=2. The back of each sealed shutter
    # recedes by .75 so it never cuts an additional segment at the centre.
    gaps=[(-.075,.09),(.057,.06),(.04,-.02),(-.15,.25),(.3,.4)]
    c=math.sqrt(.99);mu=c+(1-c)*(np.arange(262144)+.5)/262144
    t=4*mu-np.sqrt(.16-16*(1-mu*mu));rho=t*np.sqrt(1-mu*mu)*(2-.0003)/(t*mu-.0003)
    F=.04+.96*(1-np.sqrt((1+mu)*.5))**5
    L=20/(math.pi*.16)*(1-c)*mu*(1-F+F*.5/(mu+1))
    ref=[int(common.ref.display(np.mean(L*np.maximum(0,np.arccos(np.clip(lo/rho,-1,1))-
                                                    np.arccos(np.clip(hi/rho,-1,1)))/math.pi))) for lo,hi in gaps]
    log('independent near-endpoint reference codes',ref)
    e=d/'engine'
    dom=e/'domain.metal';tile=e/'domain_tile.metal'
    a,b=dom.read_text(),tile.read_text()
    cases=[(0,1,False),(45,1,False),(90,1,False),(0,8,False),(0,1,True)]
    if rotateBuried:cases.extend([(45,1,True),(90,1,True)])
    for angle,split,buried in cases:
        if onlyBuried and not buried:continue
        co=math.cos(math.radians(angle));si=math.sin(math.radians(angle))
        def pt(x,y=0,z=0):return [co*x-si*y,si*x+co*y,z]
        p=d/f'{angle}-{split}-{buried}';p.mkdir()
        v=[];ix=[];draws=[]
        def quad(*points):
            k=len(v);v.extend([*q,0,0,-1,0,0] for q in points)
            ix.extend(k+j for j in (0,1,2,0,2,3))
        quad([-1,-1,4],[-1,1,4],[1,1,4],[1,-1,4])
        draws.append(dict(first=0,count=6,material=0,object=0))
        for obj,s in enumerate(([-1,1,-1] if buried else [-1,1]),1):
            start=len(ix)
            def ring(y):return [pt(s*x,y,z) for x,z in [(0,2),(2,2),(2,1.6),(.75,1.6)]]
            quad(*ring(-1));quad(*reversed(ring(1)))
            for j in range(split):
                lo=ring(2*j/split-1);hi=ring(2*(j+1)/split-1)
                for k in range(4):quad(lo[k],lo[k-1],hi[k-1],hi[k])
            draws.append(dict(first=start,count=len(ix)-start,material=0,object=obj))
        np.asarray(v,'<f').tofile(p/'vertices.bin');np.asarray(ix,'<u4').tofile(p/'indices.bin')
        mat=dict(base=[1]*4,roughness=1,metallic=0,cutoff=-1,emissive=[0]*3)
        (p/'scene.json').write_text(json.dumps(dict(materials=[mat],draws=draws)))
        fs=[dict(eye=[-.015/3840,.0084375/2160,3.5],forward=[0,0,1],right=[.03,0,0],up=[0,.016875,0],
                 tint=[1]*3,ambient=[0]*3,lights=[dict(position=[0,0,0],radius=.4,power=[10]*3)],
                 offsets=[[0]*3,pt(lo),pt(hi),pt(lo-.04)]) for lo,hi in gaps]
        (p/'frames.json').write_text(json.dumps(fs))
        for k,m in [('spiral',-1),('old',23),('rim',31),('adaptive',32),('arc',31),('marker',31)]:
            if k=="marker" and not marker:continue
            if rotateBuried and k not in ('rim','arc','marker'):continue
            # Disable moment substitution to test the actual inverse sampler.
            # Blacken nonconstant successful outline reads to prove exercise.
            dom.write_text(a.replace('if(smooth&&(shape','if(false&&smooth&&(shape') if k=='arc' else a)
            tile.write_text(b.replace('if(key.z&0x80000000u){','if(key.z&0x80000000u){return 3;') if k=='marker' else b)
            run.MODES[k]=options(product or m,16)
            im=run.invoke(e/'world',p,k,len(fs),0,p/k,range(len(fs)))
            values=[int(im[i][1080,1920,0]) for i in range(len(fs))]
            log(angle,split,buried,k,values)
            del im;shutil.rmtree(p/k)
            need(values[2]==0 and values[-1]==0,'closed support')
            if not buried and k in ('rim','adaptive','arc'):
                need(max(abs(np.asarray(values)-ref))<=int(k=='arc'),'moving gap')
            if rotateBuried and k!='marker':need(max(abs(np.asarray(values)-ref))<=1,'buried gap')
            if k=='marker':need(not any(values),'expected an actual shutter contour read')
    dom.write_text(a);tile.write_text(b)

def instrumentation(edit,peeled=False):
    counts(edit)
    # Extend the scratch histogram to 128 entries.
    for f in ('world.mm','finite.metal'):
        for old,new in ([('contents+1920*1088-12,0,192','contents+1920*1088-32,0,512'),
                         ('p+1920*1088-12','p+1920*1088-32'),('j<48;j++)printf','j<128;j++)printf')] if f=='world.mm' else
                        [('out+1920*1088-12','out+1920*1088-32'),('i>=1920*1088-12','i>=1920*1088-32')]):
            edit(f,old,new)
    edit('domain_tile.metal','if(box.w==0)','cell.reserved=0;if(box.w==0)')
    for needle,bit in [(('if(max(min(l[k]-B[k],D[k]-r-h[k]),min(-h[k]-B[k],l[k]-D[k]-r))<=pad+.00041f)return 0;' if peeled else 'if(room[k]<=pad+.00041f)return 0;'),0),
                       ('if(abs(h)<=dot(abs(n),B)+pad*(length(n)+length(b-a)*length(c-a)))return 0;',1),
                       ('if(!away&&near)return 0;',2),('if(!inside)return 0;',3),
                       ('if(count+vars.size>10)return 0;',5)]:
        edit('contour.metal',needle,needle.replace('return 0;',f'{{cell.reserved.x|={1<<bit}u;return 0;}}'))
    edit('contour.metal','uint E=rimVar(vars,pair.x,pair.y);','uint E=rimVar(vars,pair.x,pair.y);if(vars.size>4)cell.reserved.x|=16;')
    edit('domain_tile.metal','if(state==2){cell.n=12;', '''cell.reserved.x|=64u<<state;
            if(state==2){cell.n=12;''')
    edit('domain_tile.metal','    uint n=cell.n;', '''    uint n=cell.n;
    if(g.stats)for(uint j=0;j<=8;j++)if(cell.reserved.x&(1u<<j))atomic_fetch_add_explicit(g.stats+48+j,1,memory_order_relaxed);''')
    edit('domain_tile.metal','if(key.z&0x80000000u){','if(key.z&0x80000000u){if(g.stats)atomic_fetch_add_explicit(g.stats+57,1,memory_order_relaxed);')
    edit('domain.metal','if(known)continue;', '''if(known){
                    if(g.stats){
                        atomic_fetch_add_explicit(g.stats+58,1,memory_order_relaxed);
                        if(pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255).type==intersection_type::none)
                            atomic_fetch_add_explicit(g.stats+59,1,memory_order_relaxed);
                    }
                    continue;
                }''')
    edit('domain.metal','if(state==3)return 0;','''if(state==3){
                    if(g.stats&&any(sum!=0))atomic_fetch_add_explicit(g.stats+60,1,memory_order_relaxed);
                    core.size=1;core.truth=65535;continue;
                }''')
    edit('domain.metal','if(m.size&&domainDark(m,seg))continue;', '''if(m.size&&domainDark(m,seg)){
                if(g.stats&&dot(a.N,w)>0&&dot(a.plane,a.V)*dot(a.plane,w)>=0&&length(seg)>.0006f){
                    intersector<triangle_data,instancing> check;
                    check.assume_geometry_type(geometry_type::triangle);
                    check.force_opacity(forced_opacity::opaque);check.accept_any_intersection(true);
                    atomic_fetch_add_explicit(g.stats+61,1,memory_order_relaxed);
                    if(check.intersect(ray(a.origin,normalize(seg),.0002f,length(seg)-.0004f),scene,255).type==intersection_type::none)
                        atomic_fetch_add_explicit(g.stats+62,1,memory_order_relaxed);
                }
                continue;
            }''')
    edit('domain.metal','if(weight<=0)continue;', '''if(g.stats){
                atomic_fetch_add_explicit(g.stats+63,1,memory_order_relaxed);
                if(weight>0)atomic_fetch_add_explicit(g.stats+64,1,memory_order_relaxed);
            }
            if(weight<=0)continue;''')
    edit('domain.metal','if(lit&&dark&&!shape){','''if(lit&&dark&&!shape){
            device const float4 *d=reinterpret_cast<device const float4*>(g.atlas);
            device const DomainCell &cell=reinterpret_cast<device const DomainCell*>(d+as_type<uint>(d[0].x)+2*tiles)[light*tiles+g.domainId-1];
            for(uint k=0;k<=8;k++)if(cell.reserved.x&(1u<<k))COUNT(65+k,1);''')
    # Count failures of the *per-reader* cap separately. Tag the scratch mask.
    edit('domain.metal','uint size,truth;','uint size,truth,cap;')
    edit('domain.metal','if(count>4)return 0;','if(count>4){m.cap=1;return 0;}')
    edit('contour.metal','if(out.size==4)return 0;','if(out.size==4){m.cap=1;return 0;}')
    edit('domain_tile.metal','if(m.size>=4){failed','if(m.size>=4){m.cap=1;failed')
    edit('domain.metal','if(sameTriangle)COUNT','if(m.cap)COUNT(74,1);if(sameTriangle)COUNT')

    # Compare actual returns with 256 independent extra hardware sites.
    # Count only exterior partial masks. Separate a used contour predicate
    # from an ordinary leaf aperture and distinguish the actual consumer.
    edit('domain.metal','uint size,truth,cap;', 'uint size,truth,cap,rim;')
    edit('contour.metal','out.truth|=truth;', 'out.rim|=uint((truth&~out.truth)!=0);out.truth|=truth;')
    edit('domain.metal','    if(g.stats!=nullptr){\n        #define COUNT','''    uint coarse=0,fine=0;
    if(g.stats!=nullptr){
        #define COUNT''')
    edit('domain.metal','        #undef COUNT','''        coarse=lit;
        if(shape==2){
            for(uint k=0;k<256;k++){
                float q=(k+.5f)/256,phi=6.2831853f*fract(k*.61803398875f+.189f);
                float3 w;
                float3 seg=sourceSegment(a,q,sqrt(q)*(cos(phi)*a.X+sin(phi)*a.Y),w);
                if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)continue;
                float len=length(seg);if(len<=.0006f)continue;
                intersector<triangle_data,instancing> pick;
                pick.assume_geometry_type(geometry_type::triangle);
                pick.force_opacity(forced_opacity::opaque);pick.accept_any_intersection(true);
                bool b=pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none;
                if(domainDark(m,seg)!=b){COUNT(75,1);COUNT(76+2*m.rim+uint(b),1);}
                fine+=!b;
            }
        }
        #undef COUNT''')
    edit('domain.metal','inline float3 domainResponse(', '''inline float3 contourAudit(BeamReader g,uint shape,uint fine,uint coarse,uint rim,uint op,float3 v){
        if(g.stats&&shape==2){
            uint base=80+8*op+24*uint(rim!=0);
            #define MARK(k) atomic_fetch_add_explicit(g.stats+base+k,1,memory_order_relaxed)
            MARK(0);
            if(fine&&fine<=32){
                MARK(1);
                if(any(v>0))MARK(2);
                if(!coarse){MARK(3);if(any(v>0))MARK(4);}
            }
            if(!fine&&any(v>0))MARK(5);
            if(fine&&!any(v>0))MARK(6);
            if(fine&&fine<256)MARK(7);
            #undef MARK
        }
        return v;
}
inline float3 domainResponse(''')
    edit('domain.metal','return sourceBRDF(a,w)*(.5f*(1+c)*projected/max(1e-8f,dot(a.N,w)));',
         'return contourAudit(g,shape,fine,coarse,m.rim,0,sourceBRDF(a,w)*(.5f*(1+c)*projected/max(1e-8f,dot(a.N,w))));')
    edit('domain.metal','    return sum/float(EMITTER_COUNT);','''    uint op=2;
#if SOURCE_METHOD==31 || SOURCE_METHOD==32 || SOURCE_METHOD==33 || SOURCE_METHOD==34 || SOURCE_METHOD==35 || SOURCE_METHOD==36
    if(m.size==1||(m.size==2&&m.truth==0xeeee))op=1;
#endif
    return contourAudit(g,shape,fine,coarse,m.rim,op,sum/float(EMITTER_COUNT));''')

def scalar(edit):
    # M31 only. Accumulate four integer jumps before testing all sign cells.
    edit('contour.metal','int4 total[4]={};','int4 jump=0;')
    edit('contour.metal','uint up=E,down=0;','for(uint i=0;i<4;i++)if(E==rimBit(i))jump[i]+=delta;')
    edit('contour.metal','''        for(uint t=0;t<4;t++){
            uint4 shift=4*t+uint4(0,1,2,3);
            total[t]+=delta*(int4((uint4(up)>>shift)&1u)-int4((uint4(down)>>shift)&1u));
        }''','')
    edit('contour.metal','    uint mask=0;', '''    int4 l=min(jump,int4(0)),h=max(jump,int4(0));
    if(layers+l.x+l.y+l.z+l.w>0)return 2;
    if(layers+h.x+h.y+h.z+h.w<=0)return 1;
    uint mask=0;''')
    edit('contour.metal','if(total[i/4][i%4]+layers>0)','if(layers+((i&1)?jump.x:0)+((i&2)?jump.y:0)+((i&4)?jump.z:0)+((i&8)?jump.w:0)>0)')

def islands(edit,reorder):
    # Post-weld external geometry. Exact coordinate adjacency, no scene labels.
    edit('domain.h','unsigned head=0;','unsigned head=0,island=0;float3 centre={};')
    edit('domain.h','unsigned original=0,patches=0,sides=0;',r'''
        unsigned original=0,patches=0,sides=0;
        unsigned components=0,pairedShell=0,shellFaces=0,closed=0,closedFaces=0,repeated=0,duplicate=0,connections=0,loose=0,multi=0;
        using Shape=std::vector<std::vector<std::array<double,3>>>;
        std::map<Shape,bool> seen;''')
    edit('domain.h','patches+=faces.size();',r'''patches+=faces.size();
            std::vector<unsigned> parent(faces.size());
            auto find=[&](unsigned i){
                while(parent[i]!=i){parent[i]=parent[parent[i]];i=parent[i];}
                return i;
            };
            struct Side{unsigned i=0,n=0;int sum=0;};
            std::map<std::pair<unsigned,unsigned>,Side> edges;
            for(unsigned i=0;i<faces.size();i++){
                parent[i]=i;auto &q=faces[i].v;
                for(unsigned j=0;j<q.size();j++){
                    unsigned x=q[j],y=q[(j+1)%q.size()];auto &s=edges[std::minmax(x,y)];
                    if(s.n++)parent[find(i)]=find(s.i);else s.i=i;
                    s.sum+=x<y?1:x>y?-1:2;
                }
            }
            std::vector<bool> open(faces.size()),unpaired(faces.size());
            for(auto &v:edges){
                auto s=v.second;connections+=s.n/2;loose+=s.n==1;multi+=s.n>2;
                if(s.n!=2)unpaired[find(s.i)]=true;
                if(s.n!=2||s.sum)open[find(s.i)]=true;
            }
            std::map<unsigned,Loop> groupsByEdge;
            for(unsigned i=0;i<faces.size();i++)groupsByEdge[find(i)].push_back(i);
            for(auto &v:groupsByEdge){
                components++;
                if(!unpaired[v.first]){pairedShell++;shellFaces+=v.second.size();}
                if(!open[v.first]){closed++;closedFaces+=v.second.size();}
                auto l=faces[v.first].lo,h=faces[v.first].hi;
                for(auto i:v.second){l=min(l,faces[i].lo);h=max(h,faces[i].hi);}
                Shape signature;
                for(auto i:v.second){
                    auto &f=faces[i];f.centre=l+h;f.island=v.first;
                    signature.emplace_back();
                    for(auto j:f.v)signature.back().push_back({double(p[j].x)-l.x,double(p[j].y)-l.y,double(p[j].z)-l.z});
                    std::sort(signature.back().begin(),signature.back().end());
                }
                std::sort(signature.begin(),signature.end());
                if(!seen.emplace(std::move(signature),true).second){repeated++;duplicate+=v.second.size();}
            }''')
    edit('domain.h','printf("domain_compile_us=',r'''printf("domain_compile_us=topology_only islands=%u shells=%u shellFaces=%u closed=%u closedFaces=%u repeat=%u duplicate=%u allPairs=%u spatialPairs=%u loose=%u multi=%u\n",
            components,pairedShell,shellFaces,closed,closedFaces,repeated,duplicate,connections,paired,loose,multi);
        printf("domain_compile_us=''')
    if reorder:
        edit('domain.h','return a.lo[k]+a.hi[k]<','if(a.island!=b.island)return a.centre[k]==b.centre[k]?a.island<b.island:a.centre[k]<b.centre[k];return a.lo[k]+a.hi[k]<')

def arcs(edit,audit,product=False):
    if not product:edit('domain.metal','// Binary visibility only.','#define TEST_ARCS 1\n// Binary visibility only.')
    if audit:
        edit('domain.metal','uint coarse=0,fine=0;','uint coarse=0,fine=0;float3 prior=0,reference=0;')
        edit('domain.metal','fine+=!b;','if(!b)reference+=sourceBRDF(a,w)/256;fine+=!b;')
        edit('domain.metal','if(shape&&predicted!=b)','if(!predicted)prior+=sourceBRDF(a,w)/float(EMITTER_COUNT);if(shape&&predicted!=b)')
        edit('domain.metal','uint rim,uint op','uint rim,float3 prior,float3 reference,uint op')
        for arg in ('0','op'):
            edit('domain.metal','coarse,m.rim,'+arg+',','coarse,m.rim,prior,reference,'+arg+',')
        edit('domain.metal','if(tri<=(1u<<k)){COUNT(35+k,1);COUNT(38+k,lit+dark);}','')
        edit('domain.metal','            MARK(0);','''            MARK(0);
            if(op==2){
                float old=dot(abs(prior-reference),float3(1)),now=dot(abs(v-reference),float3(1));
                uint index=now<old?35u:now>old?36u:37u;
                atomic_fetch_add_explicit(g.stats+index,1,memory_order_relaxed);
                if(fine&&fine<=32)atomic_fetch_add_explicit(g.stats+index+3,1,memory_order_relaxed);
            }''')
        edit('domain.metal','if(weight>0)atomic_fetch_add_explicit(g.stats+64','''if(!simple&&j==g.domainId%EMITTER_COUNT){
                        float z=1-q,s=sqrt(q*(2-q));uint open=0;
                        for(uint k=0;k<1024;k++){
                            float f=2*M_PI_F*(k+.5f)/1024;
                            float3 v=t*(z*a.k+s*(cos(f)*a.X+sin(f)*a.Y))-.0003f*a.N;
                            open+=!domainDark(m,v);
                        }
                        atomic_fetch_add_explicit(g.stats+47,1,memory_order_relaxed);
                        if(abs(weight*1024-open)>4.01f)atomic_fetch_add_explicit(g.stats+4,1,memory_order_relaxed);
                    }
                    if(weight>0)atomic_fetch_add_explicit(g.stats+64''')
        # Keep op=2 as the comparable population, even though general
        # masks now sample visible arcs. Count blocked mapped sites.
        edit('domain.metal','if(weight>0)atomic_fetch_add_explicit(g.stats+64,1,memory_order_relaxed);','''if(weight>0){
                    atomic_fetch_add_explicit(g.stats+64,1,memory_order_relaxed);
                    if(!simple){
                        atomic_fetch_add_explicit(g.stats+32,1,memory_order_relaxed);
                        float3 v=t*w-.0003f*a.N;float len=length(v);
                        if(domainDark(m,v))atomic_fetch_add_explicit(g.stats+33,1,memory_order_relaxed);
                        intersector<triangle_data,instancing> test;
                        test.assume_geometry_type(geometry_type::triangle);
                        test.force_opacity(forced_opacity::opaque);test.accept_any_intersection(true);
                        if(len>.0006f&&test.intersect(ray(a.origin,v/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none)
                            atomic_fetch_add_explicit(g.stats+34,1,memory_order_relaxed);
                    }
                }''')

def stable(edit):
    edit('domain.metal','#if defined(STABLE_EDGE) || defined(TEST_LOCAL_EDGES)',
         '#define TEST_LOCAL_EDGES 1\n#if defined(STABLE_EDGE) || defined(TEST_LOCAL_EDGES)')

def peel(edit):
    # Remove nonincident faces before projecting an entire cluster. The
    # same depth multiplies B and source radius, so interpolate the box
    # widths along the segment. Endpoint bounds still include both biases.
    edit('contour.metal','if(room[k]<=pad+.00041f)return 0;', '''if(room[k]<=pad+.00041f){
        float3 gap=abs(D)-r-B;
        k=gap.x>=max(gap.y,gap.z)?0:gap.y>=gap.z?1:2;
    }
    uint active=0;''')
    edit('contour.metal','        float3 n=cross(b-a,c-a);','''        {float3 l=min(a,min(b,c)),h=max(a,max(b,c));
        for(uint t=3;t<as_type<uint>(p[f].w);t++){l=min(l,p[f+t].xyz);h=max(h,p[f+t].xyz);}
        l-=x;h-=x;
        if(!domainBox(l-B-pad,h+B+pad,D-r+B,D+r-B))continue;
        if(max(min(l[k]-B[k],D[k]-r-h[k]),min(-h[k]-B[k],l[k]-D[k]-r))<=pad+.00041f)return 0;
        active|=1u<<j;}
        float3 n=cross(b-a,c-a);''')
    edit('contour.metal','int delta=mul.x+mul.y;', '''mul*=int2((uint2(active)>>uint2(abs(pair.zw)))&1u);
        int delta=mul.x+mul.y;''')
    edit('contour.metal','if(!inside)return 0;', '''if(!inside&&!domainBox(min(a,b)-B-pad,max(a,b)+B+pad,D-r+B,D+r-B))continue;
        if(!inside)return 0;''')

def detail(edit):
    # Receiver-weighted flags. Several different obstacles can fail
    # independently in one box, so these categories can overlap.
    edit('contour.metal','cell.reserved.x|=1u;return 0;', '''cell.reserved.x|=1u;
        bool launch=all(lo<=B+pad+.00041f)&&all(hi>=-B-pad-.00041f);
        float3 d=max(max(lo-D,D-hi),0.f);
        bool source=length(d)<=r+pad+.00041f;
        cell.reserved.y|=uint(launch)+2*uint(source)+4*uint(!launch&&!source);
        return 0;''')
    edit('contour.metal','cell.reserved.x|=8u;return 0;', '''cell.reserved.x|=8u;
        float t=dot(a,D)/dot(a,a),u=dot(b,D)/dot(b,b);
        if((t>=1&&length(a*t-D)<r)||(u>=1&&length(b*u-D)<r))cell.reserved.y|=8u;
        if(!domainBox(min(a,b)-B-pad,max(a,b)+B+pad,D-r+B,D+r-B))cell.reserved.y|=16u;
        return 0;''')
    edit('domain.metal','if(m.cap)COUNT(74,1);','''for(uint k=0;k<5;k++)if(cell.reserved.y&(1u<<k))COUNT(32+k,1);
            if(m.cap)COUNT(74,1);''')
    # Counters 35,36 are legacy patch statistics. Suppress them here.
    edit('domain.metal','COUNT(35+k,1);','')

def dominance(edit):
    # If already a union of blocked halfspaces, absorb a further one
    # when either predicate dominates throughout the complete sphere.
    # This preserves even a narrow unblocked strip between moving rims.
    edit('contour.metal','out.truth|=truth;', '''    if(n==1&&m.size&&m.size<4&&
           m.truth==(m.size==1?0xaaaa:m.size==2?0xeeee:0xfefe)){
        float3 v=out.edge[m.size];
        for(uint i=0;i<m.size;i++){
            float3 u=m.edge[i];
            if(dot(D,u+v)>r*length(u+v)+pad)return 3;
            float b=r*length(u-v)+pad,d=dot(D,u-v);
            if(d>b)return 1;
            if(d< -b){out.edge[i]=v;out.size=m.size;m=out;return 1;}
        }
    }
    out.truth|=truth;''')

def witness(edit):
    # Append room for up to 32 first disagreements per pose. Same selected
    # records as the audit, including its original histogram exclusion.
    edit('beams.metal','uint domainId;','uint domainId,pixel;')
    edit('finite.metal','g.domainId=1+2*','g.pixel=(32*(pos.y/16)+pos.y%16)*3840+32*(pos.x/16)+pos.x%16;g.domainId=1+2*')
    edit('world.mm','1920*1088*16 options','(1920*1088+256)*16 options')
    edit('domain.metal','if(domainDark(m,seg)!=b){','''float margin=INFINITY;
                for(uint edge=0;edge<m.size;edge++)margin=min(margin,abs(dot(m.edge[edge],seg))/len);
                COUNT(47,1);if(margin<=2e-6f)COUNT(4,1);
                if(domainDark(m,seg)!=b){''')
    edit('domain.metal','COUNT(75,1);COUNT(76+', '''uint slot=COUNT(75,1);
                    if(slot<32){
                        float score=INFINITY;
                        for(uint i=0;i<m.size;i++)score=min(score,abs(dot(m.edge[i],seg))/len);
                        uint base=128+slot*32;
                        float3 dir=seg/len;
                        float3 value=sourceBRDF(a,w)*(2/(a.d2*(2-a.cap)))*invPi/256;
                        for(uint i=0;i<3;i++){
                            atomic_store_explicit(g.stats+base+16+i,as_type<uint>(value[i]),memory_order_relaxed);
                            atomic_store_explicit(g.stats+base+i,as_type<uint>(a.origin[i]),memory_order_relaxed);
                            atomic_store_explicit(g.stats+base+3+i,as_type<uint>(seg[i]),memory_order_relaxed);
                            atomic_store_explicit(g.stats+base+6+i,as_type<uint>(dir[i]),memory_order_relaxed);
                        }
                        atomic_store_explicit(g.stats+base+19,g.pixel,memory_order_relaxed);
                        atomic_store_explicit(g.stats+base+9,as_type<uint>(score),memory_order_relaxed);
                        atomic_store_explicit(g.stats+base+10,g.domainId,memory_order_relaxed);
                        atomic_store_explicit(g.stats+base+11,light,memory_order_relaxed);
                        atomic_store_explicit(g.stats+base+12,k,memory_order_relaxed);
                        atomic_store_explicit(g.stats+base+13,b,memory_order_relaxed);
                        atomic_store_explicit(g.stats+base+14,m.rim,memory_order_relaxed);
                        atomic_store_explicit(g.stats+base+15,m.size,memory_order_relaxed);
                    }
                    COUNT(76+''')
    edit('world.mm','printf("audit");',r'''for(unsigned k=0;k<hist[75]&&k<32;k++){
            printf("contact");for(unsigned j=0;j<20;j++)printf(" %u",hist[128+k*32+j]);puts("");
        }printf("audit");''')

def inspect(p,e,m,n,states):
    import subprocess
    src=p/'sphere'
    s=subprocess.check_output([e,*options(m,n).split(),'--scene',src/'scene.json','--count',str(states),'--out',p/f'w{m}'],text=True)
    v=np.fromfile(src/'vertices.bin','<f').reshape(-1,8)[:,:3]
    ix=np.fromfile(src/'indices.bin','<u4')
    frames=run.load(src/'frames.json')
    draws=run.load(src/'scene.json')['draws']
    pose=0
    for line in s.splitlines():
        if line.startswith('audit '):
            h=list(map(int,line.split()[1:]));pose+=1
            log('checked, inside guard, disagreements, detail',h[47],h[4],h[75],h[32:37])
        if not line.startswith('contact '):continue
        raw=np.asarray(line.split()[1:],'<u4')
        x=raw[:10].view('<f').astype(float)
        o,seg,w=x[:3],x[3:6],x[6:9]
        log(p.name,m,pose,'pixel',int(raw[19]%3840),int(raw[19]//3840),'origin, segment, submitted direction, nearest mask sine',x,'tile+1, light, extra site, hardware dark, contour, size',raw[10:16])
        log('absolute one-node RGB radiance',raw[16:19].view('<f')*frames[pose]['lights'][raw[11]]['power'])
        # Compare the ideal segment to its rounded hardware direction.
        # Mesh positions and motion inputs are binary32. Translate in binary64.
        for q in [seg/np.linalg.norm(seg),w]:
            near=[]
            for b in draws:
                i=b['first'];tri=v[ix[i:i+b['count']].reshape(-1,3)]
                a=tri.astype(float)+np.asarray(frames[pose]['offsets'][b['object']],'<f')-o
                ok=((a.min(1)<=np.maximum(0,seg)+.00001)&(a.max(1)>=np.minimum(0,seg)-.00001)).all(1)
                y=a[ok];u=y[:,1]-y[:,0];z=y[:,2]-y[:,0]
                dot=lambda a,b:np.sum(a*b,axis=-1)
                det=dot(u,np.cross(q,z))
                with np.errstate(all='ignore'):
                    t=dot(y[:,0],np.cross(u,z))/dot(q,np.cross(u,z))
                    r=dot(-y[:,0],np.cross(q,z))/det
                    h=dot(q,np.cross(-y[:,0],u))/det
                margin=np.minimum(np.minimum(r,h),1-r-h)
                for j in np.flatnonzero((t>=.0002)&(t<=np.linalg.norm(seg)-.0004)&(margin>=-1e-4)):
                    near.append((float(t[j]),float(margin[j]),int(i//3+np.flatnonzero(ok)[j])))
            log('hits',sum(margin>=0 for t,margin,k in near),'nearest (t, min barycentric, triangle)',sorted(near)[:3])
    need(pose==states,'witness replay length')

def guarded(edit):
    # Keep exactly the same audit population. Append 16 extra counters.
    edit('world.mm','1920*1088*16 options','(1920*1088+4)*16 options')
    edit('world.mm','contents+1920*1088-32,0,512','contents+1920*1088-32,0,576')
    edit('world.mm','j<128;j++)printf','j<144;j++)printf')
    edit('domain.metal','if(domainDark(m,seg)!=b){','''uint answer=sampleSupport(shape,m,seg);
                bool simple=m.size==1||(m.size==2&&m.truth==0xeeee);
                COUNT(128,1);
                if(!answer)COUNT(129,1);
                if(answer&&((answer==3)!=b))COUNT(130,1);
                if(simple){if(domainDark(m,seg)!=b)COUNT(131,1);}
                else {COUNT(132,1);if(!answer)COUNT(133,1);}
                if(domainDark(m,seg)!=b){''')
    edit('domain.metal','        if(answer==3)continue;', '''        if(g.stats&&!remap){
            float len=length(seg);
            if(len>.0006f&&dot(a.N,w)>0&&dot(a.plane,a.V)*dot(a.plane,w)>=0){
                if(!answer){
                    if(shape==2||(m.size&&domainDark(m,seg)))atomic_fetch_add_explicit(g.stats+134,1,memory_order_relaxed);
                }else{
                    intersector<triangle_data,instancing> probe;
                    probe.assume_geometry_type(geometry_type::triangle);
                    probe.force_opacity(forced_opacity::opaque);probe.accept_any_intersection(true);
                    bool b=probe.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none;
                    atomic_fetch_add_explicit(g.stats+135,1,memory_order_relaxed);
                    if(b!=(answer==3))atomic_fetch_add_explicit(g.stats+136,1,memory_order_relaxed);
                }
            }
        }
        if(answer==3)continue;''')
    edit('domain.metal','                    sum+=sourceDisk(scene,a,rule.x,','''                    if(g.stats)atomic_fetch_add_explicit(g.stats+137,1,memory_order_relaxed);
                    sum+=sourceDisk(scene,a,rule.x,''')
    edit('domain.metal','if(weight<=0)continue;', '''                if(weight<=0)continue;
                if(g.stats){
                    float3 v=t*w-.0003f*a.N;float len=length(v);
                    intersector<triangle_data,instancing> probe;
                    probe.assume_geometry_type(geometry_type::triangle);
                    probe.force_opacity(forced_opacity::opaque);probe.accept_any_intersection(true);
                    bool b=len>.0006f&&probe.intersect(ray(a.origin,v/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none;
                    uint index=(m.size==1||(m.size==2&&m.truth==0xeeee))?138:141;
                    atomic_fetch_add_explicit(g.stats+index,1,memory_order_relaxed);
                    if(b)atomic_fetch_add_explicit(g.stats+index+1,1,memory_order_relaxed);
                    if(domainDark(m,v))atomic_fetch_add_explicit(g.stats+index+2,1,memory_order_relaxed);
                }''')

def bands(edit):
    # Count uncertainty once. Check both masses on an independent ring
    # lattice against direct evaluation of the shifted inequalities.
    edit('domain.metal','if(patch<=(1u<<k)){COUNT(41+k,1);COUNT(44+k,lit+dark);}','')
    edit('domain.metal','uint index=now<old?', '''if(now>old)atomic_fetch_max_explicit(g.stats+41,as_type<uint>(now-old),memory_order_relaxed);
                if(old>now)atomic_fetch_max_explicit(g.stats+42,as_type<uint>(old-now),memory_order_relaxed);
                if(any(prior>0)&&!any(v>0))atomic_fetch_add_explicit(g.stats+43,1,memory_order_relaxed);
                uint index=now<old?''')
    edit('world.mm','printf("audit");',r'''printf("domain_compile_us=per_pose_L1_delta_max %.9g %.9g\n",((float*)hist)[41],((float*)hist)[42]);printf("audit");''')
    edit('domain.metal','if(!simple&&j==g.domainId%EMITTER_COUNT){','if(false){')
    edit('domain.metal','                    if(masses.y>0&&bandClear','''                    if(g.stats){
                        if(masses.y>0)atomic_fetch_add_explicit(g.stats+137,1,memory_order_relaxed);
                        if(j==g.domainId%EMITTER_COUNT){
                            uint2 hits=0;
                            for(uint k=0;k<1024;k++){
                                float phi=2*M_PI_F*(k+.5f)/1024,z=1-q;
                                float3 v=t*(z*a.k+sqrt(q*(2-q))*(cos(phi)*a.X+sin(phi)*a.Y))-.0003f*a.N;
                                bool uncertain=false;
                                for(uint i=0;i<m.size;i++)uncertain|=abs(dot(m.edge[i],v))<=2e-6f*(t+.0003f);
                                hits+=uint2(!uncertain&&!domainDark(m,v),uncertain);
                            }
                            atomic_fetch_add_explicit(g.stats+47,1,memory_order_relaxed);
                            if(any(abs(masses*1024-float2(hits))>8.01f)||masses.x+masses.y>1.000001f)
                                atomic_fetch_add_explicit(g.stats+4,1,memory_order_relaxed);
                        }
                    }
                    if(masses.y>0&&bandClear''')

def frames(d,args):
    import subprocess
    e=d/'engine'
    subprocess.run(['sh',e/'build.sh'],check=True)
    for room,setup in [('town',prepare),('second',domain_scene.prepare)]:
        p=d/room;p.mkdir();setup(p)
        for m in args.methods:
            k=str(m);run.MODES[k]=options(m,args.count);c={}
            t=run.invoke(e/'world',p/'sphere',k,args.states,0,p/k,counters=c)
            log(room,m,t,c)

def main(d):
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('task',choices=['fixture','audit','operation','witness','guard','frames'])
    a.add_argument('--methods',type=int,nargs='+',default=[31])
    a.add_argument('--count',type=int,default=64)
    a.add_argument('--states',type=int,default=8)
    a.add_argument('--scalar',action='store_true')
    a.add_argument('--topology',choices=['spatial','islands'])
    a.add_argument('--dominance',action='store_true')
    a.add_argument('--arcs',action='store_true')
    a.add_argument('--stable',action='store_true')
    a.add_argument('--peel',action='store_true')
    a.add_argument('--detail',action='store_true')
    args=a.parse_args()
    need(not args.arcs or args.methods==[31] and not args.detail,'general arcs use 31 and their own counters')
    need(not args.detail or args.task in ('audit','witness') and not args.peel,'detail needs unpeeled counters')
    need(not args.scalar or args.methods==[31],'scalar only implements 31')
    need(args.task in ('operation','frames','guard','fixture') or all(m in (23,30,31,33) for m in args.methods),'audit assumes nonadaptive masks')
    e=d/'engine';e.mkdir()
    source=run.WORLD/'engine'
    files=run.files(source)
    for name in files:shutil.copy2(source/name,e/name)
    need(files==run.files(e)==run.files(source),'source changed')
    log('source',comparison.fingerprint(files))
    if args.task=='frames':return frames(d,args)
    if args.task=='fixture':
        import subprocess
        need(not any([args.scalar,args.topology,args.stable,args.peel]),'fixture supports dominance only')
        subprocess.run(['sh',e/'build.sh'],check=True)
        if args.dominance or args.arcs:
            def edit(f,x,y):
                p=e/f;s=p.read_text();need(s.count(x)==1,'fixture anchor');p.write_text(s.replace(x,y))
            if args.dominance:dominance(edit)
            if args.arcs:arcs(edit,False)
        prod=args.methods[0] if args.methods in ([35],[36]) else 0
        return fixture(d,args.dominance or args.arcs or prod,args.arcs or prod,prod)
    def patch(edit):
        if args.stable:stable(edit)
        if args.peel:peel(edit)
        if args.task=='operation':replay(edit)
        else:instrumentation(edit,args.peel)
        if args.task=='guard':
            need(args.methods in ([34],[35],[36]),'one guarded method at a time')
            guarded(edit)
            if args.methods in ([35],[36]):arcs(edit,True,True)
            if args.methods==[36]:bands(edit)
        if args.arcs:arcs(edit,args.task!='operation')
        if args.detail:detail(edit)
        if args.task=='witness':witness(edit)
        if args.dominance:dominance(edit)
        if args.topology:islands(edit,args.topology=='islands')
        if args.scalar:scalar(edit)
    aperture_replay.install(e,patch)
    failed=False
    for room,setup in [('town',prepare),('second',domain_scene.prepare)]:
        p=d/room;p.mkdir();setup(p)
        for m in args.methods:
            if args.task=='witness':inspect(p,e/'world',m,args.count,args.states);continue
            h=acquire(p,e/'world',m,args.count,f'{room}-{m}',args.states)
            if h is not None:
                log('mixed, admitted, primary binary mismatches, extra partial mismatches',
                    *map(int,h[[13,14,11,75]]))
                log('moment / arc / general, ordinary then outline (columns in CONTOUR_LAW)',h[80:128].reshape(6,8))
                if args.task=='guard':
                    log('guard',h[128:].tolist())
                    failed|=any(h[k] for k in (4,130,136,139,140,142,143))
                else:failed|=any(h[k] for k in (11,59,60,62,75))
    need(not failed,'binary disagreement')
if __name__=='__main__':sys.exit(scratch.managed(main))
