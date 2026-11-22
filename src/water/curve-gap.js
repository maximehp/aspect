// Each time coefficient is a cubic in material depth. Subdividing the
// same Bernstein polynomial tightens the geometric proof without adding
// any new velocity constraints or changing the material trajectory.
import { cubicExtrema } from './curve-fibers.js';

const minimum=c=>Math.min(...cubicExtrema(c).map(v=>v.value));
function certified(rows,budget) {
  if(rows.every(c=>minimum(c)>=0)) return true;
  if(minimum(rows[0])<0 || minimum(rows.at(-1))<0 || !budget.remaining) return false;
  budget.remaining--;
  const left=[rows[0]],right=[rows.at(-1)];
  let layer=rows;
  while(layer.length>1) {
    layer=layer.slice(1).map((row,k)=>row.map((v,j)=>(v+layer[k][j])/2));
    left.push(layer[0]); right.push(layer.at(-1));
  }
  return certified(left,budget) && certified(right.reverse(),budget);
}

export function traceDeficit(powers,h,eps,touching,violation) {
  const order=powers.length-1,rows=[],misses=[];
  let deficit=0;
  for(let k=0;k<=order;k++) {
    const c=[...powers[0]];
    let w=1;
    for(let j=1;j<=k;j++) {
      w*=(k+1-j)/(order+1-j);
      for(let i=0;i<4;i++) c[i]+=w*powers[j][i];
    }
    const allowed=k===0 ? eps : touching ? eps/4 : 0;
    rows.push(c.map(v=>v+allowed));
    for(const {t,value} of cubicExtrema(c)) {
      if(!Number.isFinite(value)) throw RangeError('Nonfinite swept material gap.');
      if(value>=-allowed) continue;
      const correction=k ? (eps/4-value)*order/(k*h) : Infinity;
      deficit=Math.max(deficit,correction);
      if(violation && k) misses.push({t,correction});
    }
  }
  if(!deficit || certified(rows,{remaining:order})) return 0;
  for(const {t,correction} of misses) violation(t,correction);
  return deficit;
}

// Strict clearance of the complete support at an interior time excludes
// sustained contact over the proposed drift. Evaluate the already bounded
// time polynomial, including its remainder, on all the boundary curves.
export function separatedFraction(curves,eps) {
  for(let k=1;k<curves[0].length;k++) {
    const t=2**-k;
    if(curves.every(rows=>{
      const c=Array.from(rows.at(-1));
      for(let j=rows.length-2;j>=0;j--) for(let i=0;i<4;i++) c[i]=rows[j][i]+t*c[i];
      return minimum(c)>eps;
    })) return t;
  }
  return 0;
}
