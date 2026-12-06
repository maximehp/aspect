// Appended to the reusable double BVH in visibility_consumer.cpp.
// No GPU masks or traversal code enter this independent contact check.
struct Sample {F o;float code;F v;float pixel;};
int main(int argc,char**argv){
    assert(argc==3);
    auto mesh=load<Triangle>(argv[1]);Tree tree(mesh);auto sites=load<Sample>(argv[2]);
    long rows[10][6]={};int printed=0;
    for(auto &s:sites){
        int code=int(s.code),method=code&7;
        bool gpu=code&16,used=code&128;
        double l=len(V(s.v));Hit h;tree.query<2>({s.o,V(s.v)*(1/l),l},h);
        bool open=h.id<0;
        auto count=[&](int k){
            long *v=rows[k];++v[0];v[1]+=h.n>=2;v[2]+=gpu!=open;
            v[3]+=used&&!open;v[4]+=!used&&open;v[5]+=method&&used!=open;
        };
        count(method);if(code&32)count(7);if(code&64)count(8);count(9);
        if(used!=open&&printed++<3)
            cout<<"dispute "<<int(s.pixel)<<" "<<method<<" "<<gpu<<" "<<used<<" "<<h.id<<" "<<h.t<<" "<<l<<"\n";
    }
    for(int k=0;k<10;k++)if(rows[k][0]){
        cout<<"check "<<k;for(auto v:rows[k])cout<<" "<<v;cout<<"\n";
    }
    return 0;
}
