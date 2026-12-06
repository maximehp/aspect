// Included inside ApertureDomain. Equal-area subtriangles follow the physical
// face under translation. Missing charts and misses of a bound always fall
// back. Neither the shape nor the allocation depends on camera or light.
int occupied=0;
bool primaryOnly=false;
std::array<float4,4> oldView{};
static constexpr unsigned bank=240*135;
unsigned firstPhysical()const{return occupied==41||occupied>=43?bank:0;}
unsigned slots()const{return occupied&&!primaryOnly?firstPhysical()+bank:bank;}
std::array<float4,MAX_LIGHTS> previousSource{};
int previousLights=0;
void charts(std::vector<Node>&nodes,std::vector<float4>&data,const std::vector<Batch>&b,
            const float *xyz,const unsigned *ix){
    double start=us();
    struct Tri {float area;unsigned j,group;};
    std::map<int,unsigned> group;
    for(unsigned k=0;k<roots.size();k++)group[b[roots[k].batch].obj]=k;
    auto point=[&](unsigned j)->float3{
        const float *x=xyz+8ull*ix[j];return {x[0],x[1],x[2]};
    };
    unsigned total=0;
    std::vector<Tri> faces;
    double allArea=0;
    for(auto &batch:b){
        check(batch.first%3==0,@"physical receiver requires aligned spans");
        total=std::max(total,unsigned(batch.first+batch.count)/3);
        if(!batch.rayVisible())continue;
        unsigned obj=group.at(batch.obj);
        for(int j=batch.first;j<batch.first+batch.count;j+=3){
            float area=.5f*length(cross(point(j+1)-point(j),point(j+2)-point(j)));
            if(area>0&&std::isfinite(area)){faces.push_back({area,unsigned(j),obj});allArea+=area;}
        }
    }
    // At most bank faces receive a chart. floor(sqrt(area/scale))²
    // approximates proportional allocation without unbounded refinement.
    auto cmp=[](Tri a,Tri b){return a.area==b.area?a.j<b.j:a.area>b.area;};
    if(faces.size()>bank){
        std::nth_element(faces.begin(),faces.begin()+bank,faces.end(),cmp);
        faces.resize(bank);
    }
    check(!faces.empty(),@"no nondegenerate receiver faces");
    auto size=[](double u){return unsigned(std::min(double(bank),sqrt(u)));};
    double lo=0,hi=2.*bank/std::min_element(faces.begin(),faces.end(),cmp)->area;
    for(int step=0;step<48;step++){
        double mid=(lo+hi)*.5;
        uint64_t count=0;
        for(auto f:faces){unsigned n=size(f.area*mid);count+=uint64_t(n)*n;}
        if(count<=bank)lo=mid;else hi=mid;
    }
    auto index=[&](){return unsigned(2*nodes.size()+data.size());};
    nodes[0].lo.y=word(index());unsigned lookup=data.size();
    data.resize(lookup+(total+1)/2);
    nodes[0].lo.z=word(index());unsigned boxes=data.size();
    data.resize(boxes+bank*2);
    nodes[0].hi.x=word(index());nodes[0].hi.y=word(roots.size());
    data.resize(data.size()+6*roots.size());
    nodes[0].hi.z=word(index());
    data.resize(data.size()+MAX_LIGHTS);
    unsigned used=0,mapped=0;
    double area=0;
    for(auto f:faces){
        unsigned n=size(f.area*lo);if(!n)continue;
        unsigned tri=f.j/3;
        data[lookup+tri/2][2*(tri%2)]=word(firstPhysical()+used+1);
        data[lookup+tri/2][2*(tri%2)+1]=word(n);
        mapped++;area+=f.area;
        float3 p=point(f.j),u=(point(f.j+1)-p)/float(n),v=(point(f.j+2)-p)/float(n);
        auto box=[&](float3 a,float3 b0,float3 c){
            float3 l=min(a,min(b0,c)),h=max(a,max(b0,c));
            data[boxes+2*used]=v4(.5f*(l+h));
            data[boxes+2*used].w=word(f.group+1);
            data[boxes+2*used+1]=v4(.5f*(h-l)+.00045f);
            used++;
        };
        for(unsigned i=0;i<n;i++)for(unsigned j=0;j<n-i;j++){
            float3 a=p+float(i)*u+float(j)*v;
            box(a,a+u,a+v);
            if(i+j+1<n)box(a+u+v,a+v,a+u);
        }
    }
    printf("occupied_us=%.3f faces=%u cells=%u area_share=%.6f\n",us()-start,mapped,used,area/allArea);
}
// Serial World completions make the previous atlas safe to reuse. Record
// geometry only. A power, camera or material-tint change cannot invalidate
// a binary visibility expression for unchanged opaque packet geometry.
void dirty(id<MTLBuffer> atlas,const Frame &a){
    float4 *b=(float4*)atlas.contents;
    auto g=b+bits(b[1].x),lamps=b+bits(b[1].z);
    auto data=b+2*bits(b[1].w);
    for(auto &r:roots){
        float3 x=data[r.shift].xyz;
        g[1]=g[0];g[0]=v4(x);
        g[0].w=!previousLights||simd_any(x!=g[1].xyz);
        g[4]=g[2];g[5]=g[3];
        g[2]=v4(r.lo+x);g[3]=v4(r.hi+x);
        // Preserve the exact preceding root bounds, including roundoff.
        g+=6;
    }
    for(int i=0;i<a.lightCount;i++){
        float4 now=a.light[i];now.w=a.lampOptions[i].w;
        lamps[i].x=i>=previousLights||simd_any(now!=previousSource[i]);
        previousSource[i]=now;
    }
    previousLights=a.lightCount;
}
