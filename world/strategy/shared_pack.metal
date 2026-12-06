// A fixed reservoir of unresolved faces. Each entry has a possible
// footprint in the same physical directions. Charge only sectors whose
// fate can still change. Throwing out a face sacrifices its still-live
// support. All entries buried by that union can be recycled immediately.
struct WalkPack {uint4 slot[WALK_SLOTS];};
inline void walkInsert(thread WalkPack &pool,uint ptr,uint group,uint maybe,
                       thread uint &unknown,uint full){
    uint live=~(unknown|full);
    maybe&=live;
    if(!maybe)return;
    uint cost=popcount(maybe),sacrifice=maybe;
    bool free=false;
    #pragma clang loop unroll(full)
    for(uint j=0;j<WALK_SLOTS;j++){
        uint v=pool.slot[j].z&live,n=popcount(v);
        if(n<cost){cost=n;sacrifice=v;}
        free|=!v;
    }
    if(!free)unknown|=sacrifice;
    live=~(unknown|full);
    if(!(maybe&live))return;
    #pragma clang loop unroll(full)
    for(uint j=0;j<WALK_SLOTS;j++)if(!(pool.slot[j].z&live)){
        pool.slot[j]=uint4(ptr,group,maybe,0);
        return;
    }
    unknown|=maybe;
}
