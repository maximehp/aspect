// Carry occupied polyhedra with the projected affine velocity. The
// exponential of a trace-free gradient preserves volume; a skew gradient
// rotates a rigid shape. A step commits only on a swept separation proof.
import { cross, dot, length, normalise, plus, scale, sub } from './geometry.js';
import { volumeEdges } from './volume-touch.js';
import { materialAt } from './volume-support.js';
import { axes, coordinate } from './volume-moments.js';
import { factorSystem } from './section-linear.js';

const mul=(a,b)=>a.map(row=>axes.map((_,j)=>row.reduce((s,x,i)=>s+x*b[i][j],0)));
const times=(a,x)=>a.map(row=>dot(row,x));
const transpose=a=>axes.map((_,i)=>a.map(row=>row[i]));
const matrixNorm=a=>Math.hypot(...a.flat());
const trace=a=>a[0][0]+a[1][1]+a[2][2];
const scaled=(a,v)=>a.map(row=>scale(row,v));

export function exponential(h) {
  const size=matrixNorm(h);
  if(!Number.isFinite(size) || size>64) throw RangeError('Affine step needs a shorter material interval.');
  const halves=Math.max(0,Math.ceil(Math.log2(size*2)));
  const a=scaled(h,2**-halves);
  let value=axes.map(row=>[...row]), term=value;
  for(let k=1;k<=18;k++) {
    term=scaled(mul(term,a),1/k);
    value=value.map((row,i)=>plus(row,term[i]));
  }
  for(let k=0;k<halves;k++) value=mul(value,value);
  return value;
}

function covariance(owner) {
  const factor=owner.density*owner.length**2;
  return coordinate.map(i=>coordinate.map(j=>factor*owner.blocks.reduce((s,b)=>s+b.moments[i+j],0)));
}

function angular(c,g) {
  const gc=mul(g,c);
  return [gc[2][1]-gc[1][2],gc[0][2]-gc[2][0],gc[1][0]-gc[0][1]];
}

function carriedGradient(owner,response,f) {
  const c=covariance(owner), next=mul(mul(f,c),transpose(f)), g=response.gradient;
  const target=angular(c,g), id=trace(next);
  const inertia=axes.map((axis,i)=>axis.map((v,j)=>v*id-next[i][j]));
  const spinFor=factorSystem(inertia);
  if(!owner.water) return {angularVelocity:owner.free ? Array.from(spinFor(target)) : response.angularVelocity};
  const inverse=m=>{ const solve=factorSystem(m); return transpose(axes.map(row=>solve(row))); };
  // Transport the velocity at each material label. Project its gradient
  // back onto zero divergence and the pre-drift angular momentum in the
  // mass metric of the new geometry. Both corrections leave its mean fixed.
  const predicted=mul(g,inverse(f)), invC=inverse(next);
  const multiplier=-trace(predicted)/trace(invC);
  const solenoidal=predicted.map((row,i)=>plus(row,invC[i],multiplier));
  const spin=spinFor(sub(target,angular(next,solenoidal)));
  return {gradient:solenoidal.map((row,i)=>row.map((v,j)=>v+cross(spin,axes[j])[i]))};
}

// Coefficients of n·exp(sH)r for s in [0,1]. The tail estimate retains
// nᵀH^k, so an invariant supporting plane can have an identically zero tail.
function projectedRows(axis,step) {
  const rows=[axis];
  for(let k=1;k<=9;k++) rows.push(scale(axes.map((_,j)=>axes.reduce((s,__,i)=>s+rows[k-1][i]*step.h[i][j],0)),1/k));
  return {rows:rows.slice(0,9),remainder:length(rows[9])*Math.exp(step.norm)};
}

function planeSweep(left,right,axis,measure=false) {
  const d=sub(right.owner.center,left.owner.center), drift=sub(right.travel,left.travel);
  const shift=dot(axis,d), speed=dot(axis,drift), eps=left.shape.tolerance+right.shape.tolerance;
  const min=Math.min(...right.r.map(r=>dot(axis,r))), max=Math.max(...left.r.map(r=>dot(axis,r)));
  if(shift+min-max < -eps) return Infinity;
  let deficit=0;
  const curvature=dot(axis,sub(right.quadratic,left.quadratic));
  const a=projectedRows(axis,left), b=projectedRows(axis,right);
  const series=(r,p)=>[...p.rows.map(row=>dot(row,r)),p.remainder*length(r)];
  const ls=left.r.map(r=>series(r,a)), rs=right.r.map(r=>series(r,b));
  for(const x of ls) for(const y of rs) {
    const c=y.map((v,k)=>v-x[k]); c[0]+=shift; c[1]+=speed; c[2]+=curvature; c[9]=-y[9]-x[9];
    // Minimum Bernstein coefficient bounds the polynomial from below.
    for(let k=0;k<=9;k++) {
      let value=c[0], factor=1;
      for(let j=1;j<=k;j++) { factor*=(k+1-j)/(10-j); value+=factor*c[j]; }
      if(!Number.isFinite(value)) throw RangeError('Nonfinite swept plane bound.');
      if(!measure && value< -eps) return Infinity;
      if(measure && k && value<Math.min(0,c[0])) deficit=Math.max(deficit,(Math.min(0,c[0])-value)*9/k);
    }
  }
  return deficit;
}

function sweptApart(a,b) {
  const delta=sub(b.owner.center,a.owner.center);
  const travel=sub(b.travel,a.travel);
  // A conservative ball bound eliminates most distant pairs at once.
  if(length(delta)>a.radius*Math.exp(a.norm)+b.radius*Math.exp(b.norm)+length(travel)+length(sub(a.quadratic,b.quadratic))) return true;
  const tryAxis=n=>planeSweep(a,b,n)===0 || planeSweep(b,a,n)===0;
  for(const face of [...a.shape.hull,...b.shape.hull]) if(tryAxis(face.normal)) return true;
  for(const [,e] of volumeEdges(a.shape)) for(const [,f] of volumeEdges(b.shape)) {
    const axis=cross(e,f);
    if(length(axis)>0 && tryAxis(normalise(axis))) return true;
  }
  return false;
}

// Express the other shape in the first shape's moving frame. An outward
// face normal is then fixed. If a vertex would enter over the interval,
// the Bernstein inequalities supply a revised bound on its initial normal
// speed. The next minimization uses that bound with the original pair term.
export function relativePlaneRows(n,leftStep,rightStep) {
  const left=[n], right=[axes], neg=scaled(leftStep,-1);
  for(let k=1;k<=8;k++) {
    left.push(scale(times(transpose(neg),left[k-1]),1/k));
    right.push(scaled(mul(right[k-1],rightStep),1/k));
  }
  const product=left.map((_,k)=>{
    let row=[0,0,0];
    for(let i=0;i<=k;i++) row=plus(row,times(transpose(right[k-i]),left[i]));
    return row;
  });
  return {left,product};
}

function movingFace(a,b,face,seconds,strict=false) {
  const n=face.normal, pole=dot(n,sub(face.points[0],a.owner.center));
  const d=sub(b.owner.center,a.owner.center), travel=sub(b.travel,a.travel), eps=a.shape.tolerance+b.shape.tolerance;
  const gaps=b.r.map(v=>dot(n,plus(d,v))-pole);
  if(gaps.some(v=>v< -eps)) return null;
  const {left,product}=relativePlaneRows(n,a.h,b.h);
  const curve=sub(b.quadratic,a.quadratic);
  const center=left.map((row,k)=>dot(row,d)+(k ? dot(left[k-1],travel) : -pole)+(k>=2 ? dot(left[k-2],curve) : 0));
  const tail=(norm,k,factorial)=>Math.exp(norm)*norm**k/factorial;
  const remCenter=length(d)*tail(a.norm,9,362880)+length(travel)*tail(a.norm,8,40320)+length(curve)*tail(a.norm,7,5040);
  const constraints=[];
  let worst=0;
  for(const [i,v] of b.r.entries()) {
    const c=product.map((row,k)=>center[k]+dot(row,v));
    c.push(-remCenter-length(v)*tail(a.norm+b.norm,9,362880));
    let deficit=0;
    for(let k=1;k<=9;k++) {
      let lower=gaps[i], weight=1;
      for(let j=1;j<=k;j++) { weight*=(k+1-j)/(10-j); lower+=weight*c[j]; }
      const threshold=strict ? Math.min(0,gaps[i]) : -eps;
      if(!Number.isFinite(lower)) throw RangeError('Nonfinite moving plane bound.');
      if(lower<threshold) deficit=Math.max(deficit,(strict ? threshold-lower : -lower)*9/k);
    }
    if(deficit) {
      // Leave a rounding margin *inside* the geometric contact tolerance.
      // A wider artificial gap severs the occupied path for pair exchange.
      const minimum=(c[1]+deficit+eps/4)/seconds;
      constraints.push({left:a.owner,right:b.owner,leftMaterial:materialAt(a.shape,b.shape.vertices[i]),rightMaterial:materialAt(b.shape,b.shape.vertices[i]),
        point:b.shape.vertices[i],normal:n,limit:-minimum});
      worst=Math.max(worst,deficit/seconds);
    }
  }
  return {constraints,worst};
}

// While convex orientations stay fixed, every separating axis gives
// lo < b*t + c*t² < hi. Intersect the open time intervals over all axes.
// There can be two intervals when the projection changes direction.
function translationContact(a,b) {
  let spans=[[0,1]];
  const travel=sub(b.travel,a.travel), curve=sub(b.quadratic,a.quadratic);
  function intersect(axis) {
    const ap=a.shape.vertices.map(p=>dot(axis,sub(p,a.owner.center)));
    const bp=b.shape.vertices.map(p=>dot(axis,sub(p,a.owner.center)));
    const lo=Math.min(...ap)-Math.max(...bp),hi=Math.max(...ap)-Math.min(...bp);
    const size=Math.max(Math.abs(lo),Math.abs(hi),Math.abs(dot(axis,travel)),Math.abs(dot(axis,curve)));
    if(!Number.isFinite(size)) throw RangeError('Nonfinite swept volume projection.');
    if(!size) return false;
    const v=dot(axis,travel)/size,c=dot(axis,curve)/size;
    if(!v && !c) return lo<0 && hi>0;
    const roots=[0,1];
    for(const level of [lo/size,hi/size]) {
      if(!c) roots.push(level/v);
      else {
        const disc=v*v+4*c*level;
        if(disc<0) continue;
        const q=-(v+(v>=0 ? 1 : -1)*Math.sqrt(disc))/2;
        if(q) roots.push(q/c,-level/q);
        else roots.push(0);
      }
    }
    const cuts=roots.filter(t=>t>=0 && t<=1).sort((x,y)=>x-y), next=[];
    for(let k=1;k<cuts.length;k++) {
      const x=cuts[k-1],y=cuts[k];
      if(x===y) continue;
      const t=(x+y)/2, d=t*(v+t*c);
      if(!(lo/size<d && d<hi/size)) continue;
      for(const [u,w] of spans) if(Math.max(x,u)<Math.min(y,w)) next.push([Math.max(x,u),Math.min(y,w)]);
    }
    spans=next;
    return spans.length>0;
  }
  for(const f of [...a.shape.hull,...b.shape.hull]) if(!intersect(f.normal)) return null;
  for(const [,e] of volumeEdges(a.shape)) for(const [,f] of volumeEdges(b.shape)) {
    const n=cross(e,f);
    if(length(n)>0 && !intersect(normalise(n))) return null;
  }
  return Math.min(...spans.map(s=>s[0]));
}

export function carryVolumes(owners,solution,seconds,accelerating,gravity,features=[]) {
  const water=[],solids=[],parts=[],maps=new Map();
  for(const o of owners) {
    const response=solution.responses.get(o.id), h=scaled(response.gradient,seconds), norm=matrixNorm(h);
    // In a wholly free component translate the reference frame through
    // g*t²/2. Shared acceleration cancels from pressure and pair extension.
    const quadratic=accelerating?.has(o.id) ? scale(gravity,.5*seconds*seconds) : [0,0,0];
    const travel=plus(scale(response.velocity,seconds),quadratic,-2), f=exponential(h);
    const center=plus(o.center,plus(travel,quadratic));
    maps.set(o,{center,f});
    if(!center.every(Number.isFinite)) throw RangeError('Volume transport exceeds the finite position range.');
    for(const shape of o.shapes) {
      const r=shape.vertices.map(p=>sub(p,o.center));
      parts.push({owner:o,shape,r,h,norm,travel,quadratic,radius:Math.max(...r.map(length))});
    }
    const meshes=(o.portions ?? o.shapes).map(s=>({
      vertices:s.vertices.map(p=>plus(center,times(f,sub(p,o.center)))),faces:s.mesh.faces.map(face=>[...face])}));
    const record={id:o.id,density:o.density,parts:meshes,velocity:[...response.velocity],...carriedGradient(o,response,f)};
    if(o.water) water.push({...record,velocityOrigin:center});
    else solids.push({...record,free:o.free});
  }
  const constraints=[];
  let unresolved=false, suggestedSeconds;
  const byShape=new Map(parts.map(p=>[p.shape,p])), touching=new Map();
  for(const {left,right,normal,points} of features) {
    const a=byShape.get(left.shape),b=byShape.get(right.shape);
    if(!touching.has(a)) touching.set(a,new Set());
    if(!touching.has(b)) touching.set(b,new Set());
    touching.get(a).add(b); touching.get(b).add(a);
    const deficit=planeSweep(a,b,normal,true);
    if(!deficit) continue;
    // A tangent plane may turn with either supporting feature.
    const forward=movingFace(a,b,{normal,points},seconds,true);
    if(forward && !forward.constraints.length) continue;
    const reverse=movingFace(b,a,{normal:scale(normal,-1),points},seconds,true);
    if(reverse && !reverse.constraints.length) continue;
    if(!Number.isFinite(deficit)) { unresolved=true; continue; }
    // Revise the normal inequality at a common point. The next candidate
    // must still prove separation over the whole interval. Equal opposite
    // impulses at that point have zero combined torque about any origin.
    const leftField=solution.responses.get(a.owner.id),rightField=solution.responses.get(b.owner.id);
    for(const p of points) {
      const closing=dot(normal,sub(leftField.velocityAt(p),rightField.velocityAt(p)));
      constraints.push({left:a.owner,right:b.owner,leftMaterial:materialAt(a.shape,p),rightMaterial:materialAt(b.shape,p),
        point:p,normal,limit:closing-(deficit+(a.shape.tolerance+b.shape.tolerance)/4)/seconds});
    }
    unresolved=true;
  }
  for(let i=0;i<parts.length;i++) for(let j=i+1;j<parts.length;j++) {
    const a=parts[i],b=parts[j];
    if(a.owner===b.owner || touching.get(a)?.has(b) || sweptApart(a,b)) continue;
    const translating=!a.norm && !b.norm;
    const fraction=translating ? translationContact(a,b) : null;
    if(translating && fraction===null) continue;
    let best;
    if(!translating && a.quadratic.every((v,i)=>v===b.quadratic[i])) {
      for(const [left,right] of [[a,b],[b,a]]) for(const face of left.shape.hull) {
        const proof=movingFace(left,right,face,seconds);
        if(proof && (!best || proof.worst<best.worst)) best=proof;
      }
      if(best && !best.constraints.length) continue;
    }
    unresolved=true;
    if(best) constraints.push(...best.constraints);
    if(fraction>0 && fraction<1) suggestedSeconds=Math.min(suggestedSeconds ?? seconds,seconds*fraction);
  }
  if(unresolved) return {status:'unresolved',constraints:suggestedSeconds ? [] : constraints,
    reason:'swept volume separation needs a shorter interval or a changed contact constraint',suggestedSeconds};
  return {status:'carried',water,solids,maps};
}
