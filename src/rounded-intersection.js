// Finite ray intersections for the independent path reference and water optics.
const dot = (a,b) => a[0]*b[0] + a[1]*b[1] + a[2]*b[2];

// Squared distance to the inner box is quadratic between consecutive core
// planes. Solve each of those intervals analytically, in order along the ray.
// Returns the first boundary crossing in (tMin,tMax], including exit rays.
function localDistance(o,d,h,r,tMin,tMax) {
  let entry = -Infinity, exit = Infinity;
  for (let i = 0; i < 3; i++) {
    if (d[i] === 0) {
      if (Math.abs(o[i]) > h[i]) return Infinity;
    } else {
      const a = (-h[i]-o[i])/d[i], b = (h[i]-o[i])/d[i];
      entry = Math.max(entry,Math.min(a,b));
      exit = Math.min(exit,Math.max(a,b));
    }
  }
  let from = Math.max(tMin,entry);
  const end = Math.min(tMax,exit);
  if (from > end || exit <= tMin || !Number.isFinite(exit)) return Infinity;
  const core = h.map(x => x-r);
  const onFace = t => {
    let outside = 0;
    for (let i = 0; i < 3; i++) {
      if (Math.abs(o[i]+d[i]*t) > core[i]) outside++;
    }
    return outside <= 1;
  };
  if (entry > tMin) {
    const offset = o.map((v,i) => Math.max(Math.abs(v+entry*d[i])-core[i],0));
    if (onFace(entry) || dot(offset,offset) <= r*r) return entry;
  }
  const events = [];
  for (let i = 0; i < 3; i++) {
    if (d[i] === 0) continue;
    for (const s of [-1,1]) {
      const t = (s*core[i]-o[i])/d[i];
      if (t > from && t < end) events.push(t);
    }
  }
  events.sort((a,b) => a-b);
  events.push(end);
  for (const until of events) {
    if (until <= from) continue;
    const mid = from + (until-from)*.5;
    let a = 0, b = 0, c = -r*r;
    for (let i = 0; i < 3; i++) {
      const p = o[i]+d[i]*mid;
      if (Math.abs(p) <= core[i]) continue;
      const q = (o[i]-Math.sign(p)*core[i])+d[i]*from;
      a += d[i]*d[i];
      b += q*d[i];
      c += q*q;
    }
    const disc = b*b-a*c;
    if (a > 0 && disc >= 0) {
      const s = Math.sqrt(disc);
      // Compute the root farther from zero first to avoid cancellation.
      const q = -b-(b < 0 ? -s : s);
      const x = q/a, y = q === 0 ? x : c/q;
      for (const root of [Math.min(x,y),Math.max(x,y)]) {
        const t = from+root;
        if (root >= 0 && t <= until && t > tMin) return t;
      }
    }
    from = until;
  }
  return exit <= tMax && onFace(exit) ? exit : Infinity;
}

// Rays may be unnormalized, e.g. direction = light - position and tMax = 1.
export function roundedBoxDistance(box,origin,direction,tMin=0,tMax=Infinity) {
  const relative = origin.map((v,k) => v-box.center[k]);
  const o = box.axes.map(axis => dot(relative,axis));
  const d = box.axes.map(axis => dot(direction,axis));
  return localDistance(o,d,box.halfSize,box.radius,tMin,tMax);
}

export function hitRoundedBox(box,origin,direction,tMin=0,tMax=Infinity) {
  const t = roundedBoxDistance(box,origin,direction,tMin,tMax);
  if (!Number.isFinite(t)) return null;
  const point = origin.map((v,k) => v-box.center[k]+t*direction[k]);
  const n = box.axes.map((axis,k) => {
    const v = dot(point,axis);
    return Math.sign(v)*Math.max(0,Math.abs(v)-(box.halfSize[k]-box.radius));
  });
  const length = Math.hypot(...n);
  const normal = point.map((_,k) => (n[0]*box.axes[0][k] + n[1]*box.axes[1][k] + n[2]*box.axes[2][k])/length);
  return { t, normal };
}
