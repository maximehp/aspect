    // Each SIMD group evaluates one receiving point. Lane zero retains
    // ordered contact learning. All hardware answers in a word arrive
    // together. Ignore answers retired earlier in the scalar order.
    uint lane=g.waveIndex;
    DomainMask m={};
    uint shape=0;
    DiskBank bank=makeBank(g,a,radius);
    PositiveSupport u={};
    if(!lane){
        shape=a.inside?0:domainRead(g,light,a.origin,a.d-.0003f*a.N,radius,m);
        u.possible=allLive();
        if(shape==1)u.possible=absent();
        else if(shape!=3&&bank.valid){
            if(shape==2)u=simpleSides(bank,a,m);
            else{
                u=tileSet(g,a,radius,light,bank);
                addBits(u.dark,initialDark(bank,a,m));addBits(u.possible,u.dark);
            }
        }
    }
    shape=simd_broadcast_first(shape);
    if(shape==3)return 0;
    m.size=simd_broadcast_first(m.size);m.truth=simd_broadcast_first(m.truth);
    for(uint i=0;i<m.size;i++)m.edge[i]=simd_broadcast_first(m.edge[i]);
    LiveSet open=allLive();
    removeBits(open,u.possible);
    uint tried=0,last=0,lead=0,strength=0;
    for(uint k=0;k<SW;k++){
        uint pending=simd_broadcast_first(u.possible.w[k]&~u.dark.w[k]);
        if(!pending)continue;
        uint bit=1u<<lane,id=0,lit=0;
        if(pending&bit){
            float3 t=emitterRule[k*32+lane],w;
            float3 v=sourceSegment(a,t.x,sqrt(t.x)*(t.y*a.X+t.z*a.Y),w);
            if(dot(a.N,w)>0&&dot(a.plane,a.V)*dot(a.plane,w)>=0){
                uint answer=sampleSupport(shape,m,v);
                float l=length(v);
                if(answer!=3){
                    lit=bit;
                    if(!answer&&l>.0006f){
                        intersector<triangle_data,instancing> pick;
                        pick.assume_geometry_type(geometry_type::triangle);
                        pick.force_opacity(forced_opacity::opaque);
                        pick.accept_any_intersection(true);
                        auto hit=pick.intersect(ray(a.origin,v/l,.0002f,l-.0004f),scene,255);
                        if(hit.type!=intersection_type::none){
                            lit=0;
                            id=g.b[g.starts[hit.instance_id]+hit.geometry_id].first/3+hit.primitive_id+1;
                        }
                    }
                }
            }
        }
        uint live=simd_sum(lit),hits=simd_sum(id?bit:0u);
        while(hits&&tried<HINTS&&bank.valid){
            uint j=ctz(hits),key=simd_shuffle(id,ushort(j)),more=(0xfffffffeu<<j);
            uint coveredHere=0;
            if(!lane){
                LiveSet covered=blockedBy(g,bank,a,radius,key,last);
                coveredHere=covered.w[k]&more;
                uint score=1+popcount(coveredHere&pending);
                for(uint h=k+1;h<SW;h++){
                    score+=popcount(covered.w[h]&u.possible.w[h]&~u.dark.w[h]);
                    u.dark.w[h]|=covered.w[h];
                }
                if(score>strength){lead=key;strength=score;}
            }
            uint remove=simd_broadcast_first(coveredHere);
            pending&=~remove;live&=~remove;hits&=more&~remove;tried++;
        }
        open.w[k]|=live;
    }
    if(lane)return 0;
    if(g.primaryClear&&!shape)publishContact(g,light,lead,strength);
    return price(a,bank,open,sourceHash(g.positiveKey+light*0x9e3779b9u+SHIFT));
}
