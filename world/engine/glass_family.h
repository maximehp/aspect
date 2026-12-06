// Experimental flat-packet compiler. For each source face retain at most four
// clear convex connectors to other faces of the same uniform dielectric.
// All intervening geometry, including cutouts, participates as solid support.
struct GlassFamily {
    using P=simd_double3;
    struct Box {
        P lo{INFINITY,INFINITY,INFINITY},hi=-lo;
        void add(P x){lo=min(lo,x);hi=max(hi,x);}
        bool misses(Box b)const{return simd_any(lo>b.hi)||simd_any(hi<b.lo);}
    };
    struct Face {
        P p[3],n,c;
        Box box;
        int obj=-1,draw=-1;
    };
    // Four float4s per face, including four linked face IDs in the last word.
    struct Record {float4 p,u,v;uint32_t next[4];};
    std::map<int,Box> motion;
    struct Fan {float4 n[4],u[4],v[4];};
    id<MTLBuffer> records=nil,counts=nil,fans=nil,cones=nil;
    int width=0;
    bool plain=false,audit=false,isolate=false,valid=false,packed=false,disabled=false,escape=false,only=false;
    static P wide(float3 v){return {v.x,v.y,v.z};}
    static float3 narrow(P v){return {float(v.x),float(v.y),float(v.z)};}
    // A separating axis is sufficient. Failure to find one costs coverage.
    // Require a strict gap for each relative face interior, including the
    // exit (a tie there would change first-contact ownership). Shared boundary
    // vertices may touch. Double predicates are empirical near degeneracy.
    static bool separate(const Face &a,const Face &b,const Face &t){
        P p[]={a.p[0],a.p[1],a.p[2],b.p[0],b.p[1],b.p[2]};
        auto axis=[&](P n){
            double lo=INFINITY,hi=-lo,l[2]={lo,lo},h[2]={hi,hi};
            for(auto x:t.p){double d=dot(n,x);lo=std::min(lo,d);hi=std::max(hi,d);}
            for(int i=0;i<6;i++){
                double d=dot(n,p[i]);int k=i/3;
                l[k]=std::min(l[k],d);h[k]=std::max(h[k],d);
            }
            return (h[0]<=lo&&h[1]<=lo&&l[0]<lo&&l[1]<lo)||
                   (l[0]>=hi&&l[1]>=hi&&h[0]>hi&&h[1]>hi);
        };
        if(axis(t.n)||axis(a.n)||axis(b.n))return true;
        for(int m=0;m<3;m++){
            P e=t.p[(m+1)%3]-t.p[m];
            if(axis(cross(e,t.n))||axis(cross(e,a.n))||axis(cross(e,b.n)))return true;
            // A plane through a shared edge may rotate between neighboring
            // faces. Test the angular bisector too, away from roundoff ties.
            if(axis(t.n-a.n)||axis(t.n-b.n))return true;
            for(int i=0;i<6;i++)for(int j=0;j<i;j++)
                if(axis(cross(e,p[i]-p[j])))return true;
        }
        for(int i=0;i<6;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)
            if(axis(cross(p[j]-p[i],p[k]-p[i])))return true;
        return false;
    }
    // Per-object hierarchy serves both bounded nearest proposals and
    // overlap rejection. Foreign objects use their relative motion boxes.
    struct Node {
        Box box;
        int face=-1,left=-1,right=-1;
    };
    struct Index {
        std::vector<Node> nodes;
        std::map<int,std::vector<int>> groups;
        std::map<int,int> roots;
        const std::vector<Face>& f;
        int build(std::vector<int>& ids,int first,int end){
            Node n;
            for(int i=first;i<end;i++){
                auto &b=f[ids[i]].box;n.box.add(b.lo);n.box.add(b.hi);
            }
            if(end==first+1)n.face=ids[first];
            else{
                int mid=(first+end)/2;
                auto d=n.box.hi-n.box.lo;
                int k=d.y>d.x?1:0;if(d.z>d[k])k=2;
                std::nth_element(ids.begin()+first,ids.begin()+mid,ids.begin()+end,
                    [&](int a,int b){return f[a].c[k]<f[b].c[k];});
                n.left=build(ids,first,mid);n.right=build(ids,mid,end);
            }
            nodes.push_back(n);return int(nodes.size())-1;
        }
        explicit Index(const std::vector<Face>& faces):f(faces){
            for(int i=0;i<int(f.size());i++)if(f[i].obj>=0)groups[f[i].obj].push_back(i);
            for(auto &[obj,ids]:groups)roots[obj]=build(ids,0,int(ids.size()));
        }
        static double lower(const Face &a,const Box &b){
            auto d=a.c-clamp(a.c,b.lo,b.hi);
            return .249999*dot(d,d);
        }
        void propose(const Face &a,int id,std::vector<std::pair<double,int>>& q)const{
            auto &n=nodes[id];
            if(q.size()==16&&lower(a,n.box)>q.front().first)return;
            if(n.face<0){
                int x=n.left,y=n.right;
                if(lower(a,nodes[y].box)<lower(a,nodes[x].box))std::swap(x,y);
                propose(a,x,q);propose(a,y,q);return;
            }
            auto &b=f[n.face];
            if(a.draw!=b.draw||dot(a.n,b.n)>-.45)return;
            P d=b.c-a.c;double z=-dot(a.n,d);
            if(z<.00021||dot(b.n,d)<.00021)return;
            for(int k=0;k<3;k++)
                if(dot(a.n,b.p[k]-a.p[0])>=0||dot(b.n,a.p[k]-b.p[0])>=0)return;
            auto p=std::make_pair(dot(d,d)-.75*z*z,n.face);
            if(q.size()==16){
                if(p>=q.front())return;
                std::pop_heap(q.begin(),q.end());q.pop_back();
            }
            q.push_back(p);std::push_heap(q.begin(),q.end());
        }
        bool clear(const Face &a,const Face &b,const Box &box,int id)const{
            auto &n=nodes[id];
            if(box.misses(n.box))return true;
            if(n.face<0)return clear(a,b,box,n.left)&&clear(a,b,box,n.right);
            auto &t=f[n.face];
            return &t==&a||&t==&b||(t.obj==a.obj&&separate(a,b,t));
        }
    };
    // A union of blocker-specific separating half spaces certifies a common
    // outgoing cone. Every blocker must have at least one separating normal.
    // m dot w > .05 gives 10 micrometres clearance by the .2 mm near endpoint.
    struct Cone {
        struct Plane {P m;double support,limit;};
        std::vector<Plane> planes;
        explicit Cone(const Face &a){
            P n=a.n,u=normalize(cross(n,abs(n.x)<.8?P{1,0,0}:P{0,1,0})),v=cross(n,u);
            for(double k:{0.,.35,.7,1.,1.5,2.5}){
                double inv=1/sqrt(1+k*k);
                double limit=(.05+k*sqrt(1-.05*.05))*inv;
                for(int i=0;i<(k==0?1:8);i++){
                    double t=i*(M_PI/4);
                    P m=(n+k*(cos(t)*u+sin(t)*v))*inv;
                    double low=std::min({dot(a.p[0],m),dot(a.p[1],m),dot(a.p[2],m)});
                    planes.push_back({m,low+1e-6,limit});
                }
            }
        }
        bool include(const Index &tree,int id,Box shift,double &limit)const{
            auto &node=tree.nodes[id];
            for(auto &plane:planes){
                if(node.face<0&&plane.limit>limit+.001)break;
                auto m=plane.m;
                double bound=dot(max(m,P{}),shift.hi)+dot(min(m,P{}),shift.lo);
                if(node.face<0)bound+=dot(max(m,P{}),node.box.hi)+dot(min(m,P{}),node.box.lo);
                else{
                    auto &p=tree.f[node.face].p;
                    bound+=std::max({dot(m,p[0]),dot(m,p[1]),dot(m,p[2])});
                }
                if(bound<=plane.support){limit=std::max(limit,plane.limit);return true;}
            }
            return node.face<0&&include(tree,node.left,shift,limit)&&include(tree,node.right,shift,limit);
        }
    };
    static bool uniform(const Material &m,Texture white){
        return m.d.optics.x==1&&m.d.mrc.x==0&&m.d.mrc.z<0&&
            m.t==white&&m.m==white&&m.n==white&&m.e==white;
    }
    void compile(id<MTLDevice> dev,NSArray *poses,const std::vector<Batch>& batches,
                 const std::vector<Material>& materials,Texture white,
                 id<MTLBuffer> vb,id<MTLBuffer> ib){
        if(!width)return;
        double start=us();
        for(auto &b:batches)if(!motion.count(b.obj)){
            for(NSDictionary *pose in poses){
                NSArray *x=pose[@"offsets"];
                check(b.obj>=0&&size_t(b.obj)<x.count,@"glass family motion range");
                motion[b.obj].add(wide(vec(x[b.obj]).xyz));
            }
        }
        auto xyz=(const float*)vb.contents;auto idx=(const uint32_t*)ib.contents;
        std::vector<Face> f(ib.length/12);
        std::vector<Record> r(f.size()+1);
        for(int j=0;j<int(batches.size());j++){
            auto &b=batches[j];check(b.first%3==0,@"glass family needs aligned index spans");
            for(int i=b.first/3;i<(b.first+b.count)/3;i++){
                auto &s=f[i];check(s.obj<0,@"glass family needs nonoverlapping index spans");
                s.obj=b.obj;s.draw=uniform(materials[b.mat],white)?j:-1;
                for(int k=0;k<3;k++){
                    auto v=xyz+8*idx[3*i+k];
                    s.p[k]=P{v[0],v[1],v[2]};s.box.add(s.p[k]);
                }
                s.c=(s.p[0]+s.p[1]+s.p[2])/3.;
                P x=s.p[1]-s.p[0],y=s.p[2]-s.p[0],n=cross(x,y);
                if(!(length(n)>1e-12)){s.draw=-1;s.n=P{};continue;}
                s.n=normalize(n);
                auto &o=r[i+1];o.p=v4(narrow(s.p[0]));
                o.u=v4(narrow(cross(y,n)/dot(n,n)));
                o.v=v4(narrow(cross(n,x)/dot(n,n)));
                o.p.w=s.n.x;o.u.w=s.n.y;o.v.w=s.n.z;
            }
        }
        Index index(f);
        if(escape){
            cones=[dev newBufferWithLength:r.size()*sizeof(float) options:MTLResourceStorageModeShared];
            check(cones!=nil,@"glass cone allocation");
            auto limits=(float*)cones.contents;
            std::fill_n(limits,r.size(),2.f);
            int count=0;
            for(int i=0;i<int(f.size());i++)if(f[i].draw>=0){
                auto &a=f[i];Cone cone(a);double limit=.05;
                for(auto &[obj,root]:index.roots){
                    Box shift;shift.hi=shift.lo=P{};
                    if(obj!=a.obj){
                        shift.lo=motion.at(obj).lo-motion.at(a.obj).hi;
                        shift.hi=motion.at(obj).hi-motion.at(a.obj).lo;
                    }
                    if(!cone.include(index,root,shift,limit)){limit=2;break;}
                }
                if(limit<1){limits[i+1]=float(limit)+.0001f;count++;}
            }
            printf("glass_cone_faces=%d\n",count);
        }
        int active=0,links=0;
        for(int i=0;i<int(f.size());i++)if(!only&&f[i].draw>=0){
            const auto &a=f[i];
            std::vector<std::pair<double,int>> options;
            index.propose(a,index.roots.at(a.obj),options);
            std::sort_heap(options.begin(),options.end());
            int n=0;
            for(auto &option:options){
                if(n==width)break;
                int j=option.second;auto &b=f[j];
                Box box=a.box;box.add(b.box.lo);box.add(b.box.hi);
                bool ok=true;
                for(auto &[obj,root]:index.roots){
                    Box sweep=box;
                    if(obj!=a.obj){
                        sweep.lo+=motion.at(a.obj).lo-motion.at(obj).hi;
                        sweep.hi+=motion.at(a.obj).hi-motion.at(obj).lo;
                    }
                    if(!index.clear(a,b,sweep,root)){ok=false;break;}
                }
                if(ok)r[i+1].next[n++]=1+j;
            }
            active+=n!=0;links+=n;
        }
        records=[dev newBufferWithBytes:r.data() length:r.size()*sizeof(Record) options:MTLResourceStorageModeShared];
        if(packed){
            fans=[dev newBufferWithLength:r.size()*sizeof(Fan) options:MTLResourceStorageModeShared];
            check(fans!=nil,@"glass fan allocation");
            auto data=(Fan*)fans.contents;
            for(size_t i=1;i<r.size();i++)for(int k=0;k<4;k++)if(r[i].next[k]){
                auto &b=r[r[i].next[k]];
                float3 n={b.p.w,b.u.w,b.v.w},d=b.p.xyz-r[i].p.xyz;
                auto &g=data[i];
                for(int j=0;j<3;j++){g.n[j][k]=n[j];g.u[j][k]=b.u[j];g.v[j][k]=b.v[j];}
                g.n[3][k]=dot(n,d);g.u[3][k]=-dot(b.u.xyz,d);g.v[3][k]=-dot(b.v.xyz,d);
            }
        }
        if(audit)counts=[dev newBufferWithLength:40 options:MTLResourceStorageModeShared];
        check(records&&(!audit||counts),@"glass family allocation");
        printf("glass_family_us=%.3f active=%d links=%d bytes=%lu\n",us()-start,active,links,records.length+fans.length+cones.length);
    }
    void bind(std::vector<Batch>& batches,const std::vector<Material>& materials,Texture white){
        valid=width!=0&&!disabled;
        if(width)for(auto &b:batches){
            auto &m=motion.at(b.obj);P x=wide(b.d.offset.xyz);
            valid&=!simd_any(x<m.lo)&&!simd_any(x>m.hi);
        }
        // Flat packets leave offset.w unused. 1 admits the shared conventional
        // material specialization. 2 also admits this frame's family map.
        if(plain)for(auto &b:batches)if(uniform(materials[b.mat],white))b.d.offset.w=valid?2:1;
    }
};
