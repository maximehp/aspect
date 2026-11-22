// The tangential second moment of a ball cut by a plane. For unit slip
// across two uniform half-spaces this is the direct load in relaxation-time
// units at normalized depth u. Here it selects trial coordinates only.
export function capProfile(u) {
  const s=Math.max(0,Math.min(1,1-u));
  return 15/16*s**3*(4/3-s+s*s/5);
}

function curvature(a,b) {
  const peak=Math.max(a,Math.min(b,1/Math.sqrt(3)));
  return 15/4*peak*(1-peak*peak);
}

// In t=(b-u)/(b-a), t^k projects onto 2(1-k)/D + 6kt/D,
// D=(k+1)(k+2). The cap is convex. Its affine projection residual
// has zero mean, so even at its minimum its magnitude cannot exceed
// the larger endpoint residual (integrate the two chords to the minimum).
function capFit(a,b) {
  const w=b-a,q=1-b,w2=w*w,scale=15/16;
  const c=[2*q*(1-q)*(2-q),w*(4/3-4*q+2*q*q),w2*(q-1),w2*w/5];
  let right=0,left=0;
  for(const [i,term] of c.entries()) {
    const k=i+2,e=scale*w2*term*(k-1)/((k+1)*(k+2));
    right+=2*e; left+=k*e;
  }
  return {error:Math.max(left,right),low:capProfile(b)-right};
}

// A centered affine fit equals the interval mean at its midpoint. Its
// smooth cap error is bounded by max(|F″|) times the squared width / 24.
export function profileKnots(scale,tolerance,observations,limit,span=[0,1]) {
  const knots=[...span],minimum=8*Math.sqrt(Math.sqrt(Number.EPSILON));
  function add(x) {
    if(!(x>span[0] && x<span[1]) || knots.some(y=>Math.abs(x-y)<minimum)) return false;
    knots.push(x); knots.sort((a,b)=>a-b); return true;
  }
  const error=(a,b)=>scale*capFit(a,b).error;
  // Reserve space for the direct observations before grading the rest.
  for(const {depth,tolerance:wanted} of observations.slice().sort((a,b)=>a.tolerance-b.tolerance || a.depth-b.depth)) {
    if(knots.length+2>limit || depth<=span[0] || depth>=span[1]) continue;
    const end=knots.findIndex(x=>x>=depth),lo=knots[end-1],hi=knots[end];
    if(depth===hi || error(lo,hi)<=wanted) continue;
    const half=Math.min(depth-lo,hi-depth);
    if(half<=minimum) continue;
    const m=scale*curvature(depth-half,depth+half);
    const width=m ? Math.max(minimum,Math.sqrt(Math.min(6*wanted,.75*tolerance)/m)) : half;
    const w=Math.min(half,2**Math.floor(Math.log2(width)));
    add(depth-w); add(depth+w);
  }
  // Reserve the taper only while this band matters at the requested
  // precision. A sign reversal of the reference load is a request for
  // resolution. No sign constraint is imposed on the physical solution.
  const resolveSign=scale*capProfile(span[0])>tolerance;
  while(knots.length<limit) {
    let largestError=tolerance,errorIndex=-1,largestSpill=0,spillIndex=-1;
    for(let i=1;i<knots.length;i++) {
      const lo=knots[i-1],hi=knots[i];
      if(hi-lo<2*minimum || observations.some(p=>lo<p.depth && p.depth<hi)) continue;
      const fit=capFit(lo,hi),error=scale*fit.error;
      if(error>largestError) { largestError=error; errorIndex=i; }
      if(resolveSign && -fit.low>largestSpill) { largestSpill=-fit.low; spillIndex=i; }
    }
    // Spend the budget on the largest absolute errors first. Halving a
    // remaining reversed tail also resolves the adjoining interval. Cutting
    // at the extrapolated zero can leave *both* children underresolved.
    const i=errorIndex<0 ? spillIndex : errorIndex;
    if(i<0 || !add((knots[i-1]+knots[i])/2)) break;
  }
  const indicator=Math.max(...knots.slice(1).map((hi,i)=>error(knots[i],hi)));
  return {knots:knots.slice(1,-1),indicator,limited:indicator>tolerance};
}
