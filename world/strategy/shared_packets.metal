// Diagnostic only. At the actual site-loop instruction, ask whether
// any spill lane still needs hardware. Count remaining queries in those
// lanes and the prior-prefix survivors at that same instruction. Ignore
// whole-reader early exits, other consumers and all nonspill lanes.
bool relevant=m.overflow&&dot(a.N,w)>0&&dot(a.plane,a.V)*dot(a.plane,w)>=0&&length(seg)>.0006f;
uint before=simd_sum(uint(relevant&&sampleSupport(0,prior,seg)!=3));
uint after=simd_sum(uint(relevant&&!answer));
if((before||after)&&simd_is_first())tally(a,22+2*uint(before>0)+uint(after>0),before,after);
