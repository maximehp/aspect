// Floating aperture partitions for offline comparisons.
const square = [[-1, -1], [1, -1], [1, 1], [-1, 1]];
const roundoff = 32 * Number.EPSILON;

const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const subtract = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
function hasArea(vertices) {
  if (vertices.length < 3) return false;
  const ox = vertices[0][0], oy = vertices[0][1];
  let area = 0;
  for (let i = 1; i < vertices.length - 1; i++) {
    const p = vertices[i], q = vertices[i + 1];
    area += (p[0] - ox) * (q[1] - oy) - (p[1] - oy) * (q[0] - ox);
  }
  return area > 0;
}

// Split both sides together so they get literally the same intersection.
// Marking a whole polygon coplanar assigns it to the positive half-space.
function split(vertices, a, b, c, tolerance, keepOutside = true) {
  let positive = false, negative = false;
  for (const p of vertices) {
    const d = a * p[0] + b * p[1] + c;
    positive ||= d > tolerance;
    negative ||= d < -tolerance;
    if (positive && negative) break;
  }
  if (!negative) return [vertices, []];
  if (!positive) return [[], vertices];
  const inside = [], outside = [];
  let p = vertices[0], dp = a * p[0] + b * p[1] + c;
  if (Math.abs(dp) <= tolerance) dp = 0;
  for (let i = 0; i < vertices.length; i++) {
    const q = vertices[i + 1] ?? vertices[0];
    let dq = a * q[0] + b * q[1] + c;
    if (Math.abs(dq) <= tolerance) dq = 0;
    if (dp >= 0) inside.push(p);
    if (keepOutside && dp <= 0) outside.push(p);
    if ((dp > 0 && dq < 0) || (dp < 0 && dq > 0)) {
      const t = dp / (dp - dq);
      const crossing = [p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])];
      inside.push(crossing);
      if (keepOutside) outside.push(crossing);
    }
    p = q;
    dp = dq;
  }
  return [inside, outside];
}

function projectedFootprint(receiver, planes) {
  if (!planes) return null;
  let uv = square, previousOrigin, delta, tolerance;
  const size = receiver.axisLengthSum ?? Math.hypot(...receiver.axisU) + Math.hypot(...receiver.axisV);
  for (let i = 0; i < planes.length; i++) {
    const { normal, origin } = planes[i];
    if (origin !== previousOrigin) {
      delta = subtract(receiver.center, origin);
      tolerance = roundoff * (Math.hypot(...delta) + size);
      previousOrigin = origin;
    }
    const a = dot(normal, receiver.axisU), b = dot(normal, receiver.axisV);
    const c = dot(normal, delta), radius = Math.abs(a) + Math.abs(b);
    // Errors in dot products depend on the input lengths, including for a
    // receiver exactly coplanar with an adjacent panel.
    // Points on the blocker's own plane only touch the end of the light
    // segment. Coplanar receiver sheets must never shadow one another.
    if (i === 0 && c + radius <= tolerance) return null;
    if (c + radius < -tolerance) return null;
    if (c - radius >= -tolerance) continue;
    const [inside] = split(uv, a, b, c, tolerance, false);
    if (inside !== uv && !hasArea(inside)) return null;
    uv = inside;
  }
  return uv;
}

function footprintEdges(polygon) {
  return polygon.map(([x, y], i) => {
    const [nx, ny] = polygon[(i + 1) % polygon.length];
    const a = y - ny, b = nx - x, c = -(a * x + b * y);
    return [a, b, c, roundoff * (Math.abs(a) + Math.abs(b) + Math.abs(c))];
  });
}

const polygonBounds = new WeakMap();
function polygonExtent(uv) {
  let left = Infinity, right = -Infinity, bottom = Infinity, top = -Infinity;
  for (const p of uv) {
    const u = p[0], v = p[1];
    left = Math.min(left, u);
    right = Math.max(right, u);
    bottom = Math.min(bottom, v);
    top = Math.max(top, v);
  }
  return [left, right, bottom, top];
}
export function boundsOf(uv) {
  let box = polygonBounds.get(uv);
  if (!box) {
    box = polygonExtent(uv);
    polygonBounds.set(uv, box);
  }
  return box;
}
function cutFootprints(footprints, lit, dark, bounds, recordCut) {
  let index=0;
  for (const polygon of footprints.values()) {
    if (!lit.length) break;
    const next = [], mask = bounds(polygon);
    let edges, span, affected=false;
    for (const original of lit) {
      const b = bounds(original);
      if (mask[0] >= b[1] || mask[1] <= b[0] || mask[2] >= b[3] || mask[3] <= b[2]) {
        next.push(original);
        continue;
      }
      edges ??= footprintEdges(polygon);
      // Thin oblique masks have overlapping axis-aligned boxes even when
      // their supporting strips are disjoint. The full cut would restore
      // the original polygon on discovering the separating edge.
      if (lit.length > 2 && !dark) {
        if (span === undefined) {
          const e = edges.reduce((best, e) => e[0]*e[0] + e[1]*e[1] > best[0]*best[0] + best[1]*best[1] ? e : best);
          const u = e[0], v = e[1], along = polygon.map(p => u*p[0]+v*p[1]);
          const lo = Math.min(...along), hi = Math.max(...along);
          const pad = 1e-11*(Math.abs(u)+Math.abs(v));
          span = (hi-lo) < .4*(u*u+v*v) ? [u,v,lo-pad,hi+pad] : null;
        }
        if (span) {
          const [u,v,lo,hi] = span;
          let below = true, above = true;
          for (const p of original) {
            const d=u*p[0]+v*p[1];
            below &&= d<lo; above &&= d>hi;
            if (!below && !above) break;
          }
          if (below || above) { next.push(original); continue; }
        }
      }
      const uncovered = [];
      let intersection = original;
      for (const edge of edges) {
        const [inside, outside] = split(intersection, edge[0], edge[1], edge[2], edge[3]);
        if (inside === intersection) continue;
        if (!hasArea(inside)) {
          intersection = null;
          break;
        }
        intersection = inside;
        if (hasArea(outside)) uncovered.push(outside);
      }
      if (intersection) {
        affected=true;
        dark?.push(intersection);
        next.push(...uncovered);
      } else {
        // A disjoint footprint should not leave artificial cuts behind.
        next.push(original);
      }
    }
    lit = next;
    if(affected && recordCut)recordCut(index);
    index++;
  }
  return lit;
}

// Finite-source integration consumes only the surviving polygons. The transient
// aperture masks need neither an identity cache nor a list of already dark cells.
function partitionReceiver(footprints, initial, visibleOnly = false, recordCut) {
  const lit = initial ? initial.filter(c => c.lit).map(c => c.uv) : [square];
  const dark = visibleOnly ? null : initial ? initial.filter(c => !c.lit).map(c => c.uv) : [];
  const visible = cutFootprints(footprints, lit, dark, visibleOnly ? polygonExtent : boundsOf,recordCut);
  const cells = visible.map(uv => ({ uv, lit: true }));
  if (dark) for (const uv of dark) cells.push({ uv, lit: false });
  return cells;
}

export { square, projectedFootprint, partitionReceiver, split };

// Intersection of two positively oriented convex aperture domains.
export function intersection(polygon,boundary) {
 let p=polygon;
 for(let i=0;i<boundary.length && p.length;i++){
   const [x,y]=boundary[i],[u,v]=boundary[(i+1)%boundary.length];
   p=split(p,y-v,u-x,x*v-y*u,0,false)[0];
 }
 return p;
}
