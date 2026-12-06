// At common parameter t, the flight hull is (1-t)*a+t*b. All obstacle
// coordinates must admit the same t, including in an oblique sheet frame.
import { interval as I, add, mul, div } from '../elementary-interval.js';
const sub = (a, b) => add(I(a), I(-b)),
  neg = (a) => [-a[1], -a[0]];
// Each independent box coordinate occurs once in each affine row.
// The two interval endpoints therefore attain the same extrema as
// all eight corners. Keep explicitly supplied correlated vertices.
function localBox(box, { rows, origin }) {
  const delta = box.map((v,j)=>add(v,neg(origin[j])));
  return rows.map(row=>delta.reduce((s,v,j)=>add(s,mul(row[j],v)),I(0)));
}
function separated(a, b, box, range) {
  let lo = range?.[0] ?? 0,
    hi = range?.[1] ?? 1;
  for (let j = 0; j < 3; j++)
    for (const [start, end] of [
      [sub(a[j][1], box[j][0])[1], sub(b[j][1], box[j][0])[1]],
      [sub(box[j][1], a[j][0])[1], sub(box[j][1], b[j][0])[1]],
    ]) {
      if (start < 0 && end < 0) return true;
      if (start < 0) lo = Math.max(lo, div(I(-start), sub(end, start))[0]);
      if (end < 0) hi = Math.min(hi, div(I(start), sub(start, end))[1]);
      if (lo > hi) return true;
    }
  if (range) {
    range[0] = lo;
    range[1] = hi;
  }
  return false;
}
function localBounds(points, { rows, origin }) {
  return rows.map((row) => {
    const vals = points.map((p) => p.reduce((s, v, j) => add(s, mul(row[j], add(v, neg(origin[j])))), I(0)));
    return [Math.min(...vals.map((r) => r[0])), Math.max(...vals.map((r) => r[1]))];
  });
}
// All possible coordinates on the emitting interval whose segment to any
// point of b can hit this physical obstacle. Both endpoint hulls use the
// same flight parameter in world coordinates and in the obstacle frame.
export function flightRange(a,b,box,bPoints,frame) {
  const t=[0,1];
  if(separated(a,b,box,t))return;
  if(frame && separated(frame.from,frame.to,frame.obstacle,t))return;
  if(box.local && separated(localBox(a,box.local),bPoints?localBounds(bPoints,box.local):localBox(b,box.local),box.local.limits,t))return;
  return t;
}
function originRange(a,b,box,axis,t){
  let [lo,hi]=a[axis];
  if(t[1]<1){
    const ends=t.map(x=>div(add(box[axis],neg(mul(I(x),b[axis]))),sub(1,x)));
    lo=Math.max(lo,Math.min(...ends.map(r=>r[0])));
    hi=Math.min(hi,Math.max(...ends.map(r=>r[1])));
  }
  if(b[axis][0]>box[axis][1])hi=Math.min(hi,box[axis][1]);
  if(b[axis][1]<box[axis][0])lo=Math.max(lo,box[axis][0]);
  if(hi>=lo)return [lo,hi];
}
export function possibleFlightOrigin(a,b,box,axis,bPoints){
  const t=flightRange(a,b,box,bPoints);
  return t&&originRange(a,b,box,axis,t);
}
// Project the same set of intercepted segments onto the two receiving
// coordinates. At fixed t the feasible receiver coordinate lies between
// pHigh + (blockLow-pHigh)/t and pLow + (blockHigh-pLow)/t.
// Both are monotone. A zero lower flight fraction gives a one-sided limit
// for open segments, including contacts on the emitting plane.
export function possibleFlightEnd(a, b, box, axes) {
  const t = flightRange(a, b, box);
  if (!t || t[1] <= 0 || t[0] >= 1) return;
  function endpoint(j, side) {
    const p = a[j][1 - side];
    if (box[j][side] === p) return p;
    const delta = sub(box[j][side], p)[side];
    if (!delta) return p;
    const outward = side ? delta > 0 : delta < 0;
    const fraction = t[outward ? 0 : 1];
    if (!fraction) return side ? Infinity : -Infinity;
    const value = add(I(p), div(I(delta), I(fraction)))[side];
    return Number.isFinite(value) ? value : b[j][side];
  }
  const ranges = axes.map((j) => [
    Math.max(b[j][0], endpoint(j, 0)),
    Math.min(b[j][1], endpoint(j, 1)),
  ]);
  if (ranges.every(([lo, hi]) => lo <= hi)) return ranges;
}
// Both aperture coordinates use the same possible flight parameter in
// the world, sheared aperture and authored obstacle frames.
export function possibleFlightOrigins(a,b,box,axes,frame){
  const support=b.ballSupports?.get(box);
  if(support){
    const {k,sign}=support;
    if(sign===1?a[k][0]>box[k][1]:a[k][1]<box[k][0])return;
  }
  const t=flightRange(a,b,box,undefined,frame);
  if(!t)return;
  const X=frame?.from??a,Y=frame?.to??b,B=frame?.obstacle??box;
  const rect=axes.map(j=>{
    const cut=originRange(X,Y,B,j,t);
    if(!cut||!frame)return cut;
    const world=originRange(a,b,box,j,t);
    if(!world)return;
    if(support?.k===j){
      if(support.sign===1)world[1]=Math.min(world[1],box[j][1]);else world[0]=Math.max(world[0],box[j][0]);
      if(world[0]>world[1])return;
    }
    const pulled=frame.pull(world,j),l=Math.max(cut[0],pulled[0]),h=Math.min(cut[1],pulled[1]);
    if(h>=l)return [l,h];
  });
  if(support&&!frame){
    const u=axes.indexOf(support.k);
    if(u>=0&&rect[u]){
      if(support.sign===1)rect[u][1]=Math.min(rect[u][1],box[support.k][1]);
      else rect[u][0]=Math.max(rect[u][0],box[support.k][0]);
      if(rect[u][0]>=rect[u][1])return;
    }
  }
  if(rect.every(Boolean))return rect;
}
export function firstFlightBlocker(a, b, obstacles, owner, aPoints, bPoints, terminal) {
  for (const box of obstacles) {
    if (
      (owner !== undefined && box.receiver === owner) ||
      (terminal !== undefined && box.receiver === terminal) ||
      separated(a, b, box)
    )
      continue;
    if (!box.local) return box;
    if (
      !separated(
        aPoints ? localBounds(aPoints, box.local) : localBox(a, box.local),
        bPoints ? localBounds(bPoints, box.local) : localBox(b, box.local),
        box.local.limits,
      )
    )
      return box;
  }
}

export function clearBoxFlight(a, b, obstacles, owner, aPoints, bPoints, terminal) {
  return !firstFlightBlocker(a, b, obstacles, owner, aPoints, bPoints, terminal);
}

// Clip positive travel against affine halfspaces with interval coefficients.
// A stationary coordinate acquires subnormal speeds under outward
// rounding. Forming their reciprocal first can overflow even for a
// crossing at t=1. Both operands here are nonnegative scalar endpoints.
function crossing(distance, speed) {
  if (distance === 0) return [0, 0];
  const t = distance / speed;
  return t === Infinity ? [Number.MAX_VALUE, Infinity] : add(I(t), I(0));
}
export function intersectRayHalfspaces(initial,conditions,outer){
  let [l,h]=initial;
  if(h<l)return;
  const e=outer?1:0;
  for(const [A,B] of conditions){
    const a=A[e],b=B[e];
    if(a<0){
      if(b<=0)return;
      l=Math.max(l,crossing(-a,b)[1-e]);
    }else if(b<0)h=Math.min(h,crossing(a,-b)[e]);
    if(h<l)return;
  }
  return [l,h];
}
