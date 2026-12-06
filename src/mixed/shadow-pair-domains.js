// Two convex bodies cannot shadow the same source direction if every
// projected pair of their vertices has the same strict angular order.
// The determinant is affine in the receiver and in each body vertex.
// Intersect its half-lines to find entire camera-independent depth slabs.
export function shadowPairDomains(shapes, gate) {
  const axis=gate.n.findIndex((x,i)=>Math.abs(x)===1 && gate.n.every((v,j)=>i===j || v===0));
  const bodies=shapes.filter(s=>s.r<0);
  if(axis<0 || bodies.length<2 || bodies.length>48) return null;
  const physical=shapes.filter(s=>!s.emissive);
  const lo=gate.c.map((_,k)=>Math.min(...physical.map(s=>s.lo[k]))),
    hi=gate.c.map((_,k)=>Math.max(...physical.map(s=>s.hi[k])));
  const span=Math.max(...hi.map((v,k)=>v-lo[k]));
  if(!Number.isFinite(span) || span>2048 || span<=0) return null;
  const guard=0.00025*span*span;
  const intervals=[];
  for(let i=0;i<bodies.length;i++)for(let j=0;j<i;j++){
    const a=bodies[i],b=bodies[j];
    for(const other of [(axis+1)%3,(axis+2)%3])for(const sign of [-1,1]){
      let lower=lo[axis],upper=hi[axis];
      // The bounding rectangles also enclose all rounded silhouette vertices.
      for(const ax of [a.lo[axis],a.hi[axis]])for(const ay of [a.lo[other],a.hi[other]])
        for(const bx of [b.lo[axis],b.hi[axis]])for(const by of [b.lo[other],b.hi[other]])
          for(const y of [lo[other],hi[other]]){
            const slope=sign*(ay-by);
            const value=sign*((ax-lo[axis])*(by-y)-(ay-y)*(bx-lo[axis]));
            if(slope===0){if(value<=guard)upper=lo[axis]-1;continue;}
            const root=lo[axis]+(guard-value)/slope;
            if(slope>0)lower=Math.max(lower,root);else upper=Math.min(upper,root);
          }
      if(upper>lower){
        // Keep the float32 region inside the real strict inequalities.
        const pad=Math.max(1,span,...lo.map(Math.abs),...hi.map(Math.abs))*0.00001;
        lower=Math.fround(lower+pad);upper=Math.fround(upper-pad);
        if(lower<upper)intervals.push({lower,upper,a:a.i,b:b.i});
      }
    }
  }
  if(!intervals.length)return null;
  const events=[...new Set(intervals.flatMap(r=>[r.lower,r.upper]))].sort((a,b)=>a-b);
  const slabs=[];
  for(let i=1;i<events.length;i++){
    const lower=events[i-1],upper=events[i];
    const pairs=[...new Set(intervals.filter(r=>r.lower<=lower && r.upper>=upper).map(r=>r.a*shapes.length+r.b))].sort((a,b)=>a-b);
    if(!pairs.length)continue;
    const prior=slabs.at(-1);
    if(prior && prior.upper===lower && pairs.length===prior.pairs.length && pairs.every((k,j)=>k===prior.pairs[j]))
      prior.upper=upper;
    else slabs.push({lower,upper,pairs});
  }
  return {axis,lo,hi,slabs,bodyCount:bodies.length};
}
