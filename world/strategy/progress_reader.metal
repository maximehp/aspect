// Every blocked actual query votes. One candidate and a cancellation
// balance are sufficient to retain any strict majority in a sequence.
// The balance ranks contention only. Ignoring a minority proves nothing.
inline void voteContact(uint id,thread uint &lead,thread uint &strength){
    if(!strength)lead=id;
    strength=lead==id?strength+1:strength-1;
}
inline void publishContact(BeamReader g,uint light,uint lead,uint strength){
    if(!lead||!g.domainId)return;
    uint score=(min(63u,strength)<<26)|lead;
    device atomic_uint *p=g.history+8*(light*tiles+g.domainId-1)+g.quadrant;
    atomic_fetch_max_explicit(p,score,memory_order_relaxed);
}
