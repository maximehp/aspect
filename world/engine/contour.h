// Optional second representation of small subtrees. Preserve the ordinary
// children. Sort matching sides together once in object coordinates. Each
// row gives the two endpoints and signed incidence on at most two faces.
// At use time opposite projections add across a silhouette, equal ones cancel.
bool contours=false;
unsigned blocks=0,paired=0;
void contourTree(std::vector<Node> &nodes,std::vector<float4>&p,unsigned i){
    unsigned end=bits(nodes[i].lo.w);
    if(end-i>31){
        contourTree(nodes,p,i+1);
        contourTree(nodes,p,bits(nodes[i+1].lo.w));
        return;
    }
    using Point=std::array<float,3>;
    std::map<Point,unsigned> id;
    std::map<std::pair<unsigned,unsigned>,std::vector<int>> sides;
    std::vector<unsigned> fs;
    for(unsigned j=i;j<end;j++){
        unsigned a=bits(nodes[j].hi.w);
        if(!a)continue;
        fs.push_back(a);
        unsigned count=bits(p[a].w),v[8];
        for(unsigned k=0;k<count;k++){
            auto q=p[a+k];v[k]=id.emplace(Point{q.x,q.y,q.z},a+k).first->second;
        }
        for(unsigned k=0;k<count;k++){
            auto u=v[k],w=v[(k+1)%count];
            sides[std::minmax(u,w)].push_back((u<w?1:-1)*int(fs.size()));
        }
    }
    unsigned pairs=0;
    for(auto &s:sides)pairs+=s.second.size()/2;
    if(!pairs)return;
    paired+=pairs;blocks++;
    unsigned begin=p.size();
    nodes[i].hi.w=word(0x40000000u|begin);
    p.push_back(float4{word(fs.size()),0,0,0});
    for(unsigned f:fs)p.push_back(float4{word(f),0,0,0});
    for(auto &s:sides){
        auto &v=s.second;
        for(unsigned k=0;k<v.size();k+=2)
            p.push_back(float4{word(s.first.first),word(s.first.second),word(v[k]),word(k+1<v.size()?v[k+1]:0)});
    }
    p[begin].y=word(p.size()-begin);
}
