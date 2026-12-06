// Disposable addition to ApertureDomain. Keep the exact raw triangle
// chain separate from the ordinary welded visibility compiler.
bool chains=false;int chainMode=0; // raw, planar, free or convex
unsigned reverseChains=0,bentChains=0,loops=0,skippedChains=0;
struct Chain {
    Loop v;
    float3 lo,hi,axis;
    unsigned head;
    bool bent;
    Loop vertices;
};
void chainBuild(std::vector<float4>&data,const std::vector<Face>&faces,const std::vector<float3>&p){
    std::vector<Chain> c;
    c.reserve(faces.size());
    for(auto &f:faces){
        float3 u=p[f.v[1]]-p[f.v[0]],v=p[f.v[2]]-p[f.v[0]];
        float3 n=cross(u,v);
        if(!(length(n)>1e-6f*length(u)*length(v))){
            links[f.head]=object;skippedChains++;continue;
        }
        c.push_back({f.v,f.lo,f.hi,normalize(n),f.head,false,f.v});
    }
    // Unlike a convex hull, an oriented sum retains openings. Accept
    // a merge only if its boundary is one simple-index closed walk.
    // A fold is safe. The axis comparison below only ranks candidates.
    struct Side { unsigned u,v,i,j;bool operator<(const Side&t)const{
        return u==t.u?v<t.v:u<t.u;
    }};
    for(unsigned pass=0;chainMode&&pass<6;pass++){
        std::vector<Side> sides;
        for(unsigned i=0;i<c.size();i++){
            auto &v=c[i].v;
            for(unsigned j=0;j<v.size();j++){
                unsigned x=v[j],y=v[(j+1)%v.size()];
                sides.push_back({std::min(x,y),std::max(x,y),i,j});
            }
        }
        std::sort(sides.begin(),sides.end());
        std::vector<unsigned> pairs;
        for(unsigned i=1;i<sides.size();i++){
            auto l=sides[i-1],r=sides[i];
            if(l<r||l.i==r.i)continue;
            if((i>1&&!(sides[i-2]<l))||(i+1<sides.size()&&!(r<sides[i+1])))continue;
            pairs.push_back(i);
        }
        if(chainMode!=2){
            // Shared diagonals often remove more interior support than
            // short sides. Try these before spending a merge on a fold.
            auto cost=[&](unsigned i){return length_squared(p[sides[i].u]-p[sides[i].v]);};
            std::stable_sort(pairs.begin(),pairs.end(),[&](auto i,auto j){return cost(i)>cost(j);});
        }
        std::vector<bool> used(c.size());
        bool changed=false;
        for(auto i:pairs){
            auto l=sides[i-1],r=sides[i];
            if(used[l.i]||used[r.i])continue;
            auto &a=c[l.i],&b=c[r.i];
            bool reverse=a.v[l.j]==b.v[r.j];
            float3 normal=reverse?-b.axis:b.axis;
            if(dot(a.axis,normal)<.72f)continue;
            auto dbl=[](float3 x)->double3{return {x.x,x.y,x.z};};
            auto n=dbl(p[a.v[1]])-dbl(p[a.v[0]]);
            double3 plane={};
            for(unsigned k=2;k<a.v.size();k++){
                plane=cross(n,dbl(p[a.v[k]])-dbl(p[a.v[0]]));
                if(length_squared(plane)>0)break;
            }
            bool bent=a.bent||b.bent||!(length_squared(plane)>0);
            for(auto j:b.v){
                auto delta=dbl(p[j])-dbl(p[a.v[0]]);
                bent|=fabs(dot(plane,delta))>1e-14*length(plane)*length(delta);
            }
            if(chainMode==1&&bent)continue;
            Loop ring;
            for(unsigned k=1;k<a.v.size();k++)ring.push_back(a.v[(l.j+k)%a.v.size()]);
            for(unsigned k=1;k<b.v.size();k++){
                unsigned j=reverse?r.j+1+b.v.size()-k:r.j+k;
                ring.push_back(b.v[j%b.v.size()]);
            }
            // Only exact A-B-A backtracks are removed. Keep collinear
            // vertices, avoiding support changes on nearly straight edges.
            for(unsigned j=0;ring.size()>=3&&j<ring.size();){
                unsigned count=ring.size();
                if(ring[j]!=ring[(j+2)%count]){j++;continue;}
                std::rotate(ring.begin(),ring.begin()+j,ring.end());
                ring.erase(ring.begin(),ring.begin()+2);j=0;
            }
            if(ring.size()<3||ring.size()>12)continue;
            bool simple=true;
            for(unsigned j=1;j<ring.size();j++)for(unsigned k=0;k<j;k++)simple&=ring[j]!=ring[k];
            if(!simple)continue;
            if(chainMode!=2){
                // Shape is an economic filter only. A nonconvex loop
                // can leave an empty kernel despite enclosing much area.
                float3 axis=normalize(a.axis+normal);
                float scale=length(max(a.hi,b.hi)-min(a.lo,b.lo));
                for(unsigned j=0;j<ring.size()&&simple;j++){
                    float3 x=p[ring[j]],e=p[ring[(j+1)%ring.size()]]-x;
                    for(unsigned h:ring)if(dot(cross(e,p[h]-x),axis)<-.015f*scale*length(e)){
                        simple=false;break;
                    }
                }
                if(!simple)continue;
            }
            a.vertices.insert(a.vertices.end(),b.vertices.begin(),b.vertices.end());
            a.v.swap(ring);b.v.clear();
            a.lo=min(a.lo,b.lo);a.hi=max(a.hi,b.hi);
            a.axis=normalize(a.axis+normal);a.bent=bent;
            links[b.head]=a.head;
            reverseChains+=reverse;used[l.i]=used[r.i]=changed=true;
        }
        if(!changed)break;
        c.erase(std::remove_if(c.begin(),c.end(),[](auto &q){return q.v.empty();}),c.end());
    }
    for(auto &q:c){
        check(data.size()<0x40000000u,@"chain offset");
        links[q.head]=object|unsigned(data.size());
        data.push_back(v4(q.lo));data.back().w=word(unsigned(q.v.size()));
        data.push_back(v4(q.hi));data.back().w=word(q.bent);
        // Include interior vertices discarded from the live contour.
        // A thin oblique sheet can straddle the launch along all three
        // Cartesian axes while remaining ordered along this extra axis.
        float l=INFINITY,h=-INFINITY;
        for(auto i:q.vertices){
            float z=dot(p[i],q.axis);
            l=std::min(l,z);h=std::max(h,z);
        }
        data.push_back(v4(q.axis));data.back().w=l;
        data.push_back(v4(p[q.v.front()]));data.back().w=h;
        for(unsigned j=1;j<q.v.size();j++)data.push_back(v4(p[q.v[j]]));
        loops++;bentChains+=q.bent;
    }
}
// Half spaces on the fixed 64-site disk. All hardware-dependent table
// layout is here. Thresholds round inward. One lookup gives 64 decisions.
void diskBuild(std::vector<float4>&data){
    printf("chains=%u bent=%u reversed=%u degenerate=%u\n",loops,bentChains,reverseChains,skippedChains);
    data[0].y=word(unsigned(data.size()));
    double x[64],y[64];
    for(unsigned i=0;i<64;i++){
        double a=2*M_PI*(i+.5)*.6180339887498948482,r=sqrt((i+.5)/64);
        x[i]=r*cos(a);y[i]=r*sin(a);
    }
    for(unsigned side=0;side<4;side++)for(int j=0;j<=16;j++){
        double u=(side&1?-1:1)*j/16.,v=(side&2?-1:1)*(16-j)/16.;
        for(int h=-32;h<32;h+=2){
            unsigned pair[4]={};
            for(unsigned i=0;i<64;i++)for(int k=0;k<2;k++)
                if(u*x[i]+v*y[i]>(h+k)/32.+2e-6)pair[2*k+i/32]|=1u<<(i%32);
            data.push_back(float4{word(pair[0]),word(pair[1]),word(pair[2]),word(pair[3])});
        }
    }
}
