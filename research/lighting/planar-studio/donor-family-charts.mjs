// Material coordinates at the projected ends and one clearance beyond a line
// of congruent elongated donors. The centerlines only choose trial functions.
// Registration still traces the individual rounded surfaces and their shadows.
import { dot, sub, cross } from '../../../src/cpu-geometry.js';
export function donorFamilyCharts(w, inwardEnds=false) {
  const groups = new Map();
  for (const s of w.shapes) {
    if (!s.axes) continue;
    const key = JSON.stringify([s.halfSize, s.radius, s.axes]);
    if (!groups.has(key)) groups.set(key, []);
    groups.get(key).push(s);
  }
  const families = [];
  for (const group of groups.values()) {
    if (group.length < 2) continue;
    const first = group[0],
      d = sub(group[1].center, first.center),
      length = Math.hypot(...d);
    if (
      !length ||
      group.some(
        (s) =>
          Math.hypot(...cross(d, sub(s.center, first.center))) >
          64 * Number.EPSILON * length * Math.max(1, Math.hypot(...sub(s.center, first.center))),
      )
    )
      continue;
    const axis = first.halfSize.indexOf(Math.max(...first.halfSize)),
      half = first.halfSize[axis];
    const transverse = Math.max(...first.halfSize.filter((_, k) => k !== axis));
    if (half <= transverse) continue;
    const ends = group.flatMap((s) =>
      [-1, 1].map((sign) => s.center.map((v, k) => v + sign * half * s.axes[axis][k])),
    );
    families.push({ ends, half, transverse, axis:first.axes[axis] });
  }
  return (c) => {
    if (!c.bounds || c.axes || c.dead) return [c];
    const face = w.faces[c.owner],
      units = [face.axisU, face.axisV].map((a) => Math.hypot(...a));
    const cuts = [c.bounds.slice(0, 2), c.bounds.slice(2)];
    for (const family of families) {
      const vectors = family.ends.map((q) => sub(q, face.center)),
        heights = vectors.map((d) => dot(d, face.normal) * c.sign);
      if (Math.max(...heights) + family.transverse <= 0) continue;
      const gap = Math.max(family.transverse, Math.min(...heights));
      if (gap >= family.half) continue;
      const range = [face.dualU, face.dualV].map((a) => {
        const z = vectors.map((d) => dot(d, a));
        return [Math.min(...z), Math.max(...z)];
      });
      // A finite long donor also changes the incident field on the interior
      // side of its projected end. Use the distance in the perpendicular
      // cross-section of this receiver to set that longitudinal length.
      if(inwardEnds){
        const long=[face.axisU,face.axisV].findIndex((a,i)=>Math.abs(dot(a,family.axis))>=units[i]*(1-8*Number.EPSILON));
        if(long>=0){
          const side=1-long;
          const transverseGap=Math.max(0,c.bounds[2*side]-range[side][1],range[side][0]-c.bounds[2*side+1])*units[side];
          const clearance=Math.max(family.transverse,Math.hypot(Math.max(0,Math.min(...heights)),transverseGap));
          if(clearance<family.half){
            const [lo,hi]=range[long],edge=cuts[long],g=clearance/units[long];
            for(const x of [lo+g,hi-g]){
              if(x>edge[0] && x<edge[1] && !edge.some(z=>Math.abs(z-x)<64*Number.EPSILON))edge.push(x);
            }
          }
        }
      }
      if (range.some(([a, b], k) => Math.max(cuts[k][0] - b, a - cuts[k][1]) * units[k] > gap)) continue;
      for (const [k, [a, b]] of range.entries()) {
        const e = cuts[k],
          g = gap / units[k];
        if (e[1] - e[0] <= 2 * g) continue;
        for (const x of [a - g, a, b, b + g]) {
          if (x > e[0] && x < e[1] && !e.some((t) => Math.abs(t - x) < 64 * Number.EPSILON)) e.push(x);
        }
      }
    }
    if (cuts.every((e) => e.length === 2)) return [c];
    cuts.forEach((e) => e.sort((a, b) => a - b));
    return cuts[0]
      .slice(1)
      .flatMap((r, i) => cuts[1].slice(1).map((t, j) => ({ ...c, bounds: [cuts[0][i], r, cuts[1][j], t] })));
  };
}

// A facing strip loses a substantial fraction of its geometric cosine mass
// within one normal clearance of either end of a parallel finite strip.
export function facingStripCharts(w, ends, widths, charts) {
  const broad = w.shapes.map((s, id) => {
    if (!s.axes) return null;
    const [thin, wide, long] = [0, 1, 2].sort((a, b) => s.halfSize[a] - s.halfSize[b]);
    if (s.halfSize[long] <= s.halfSize[wide] || s.halfSize[wide] <= s.halfSize[thin]) return null;
    return { s, id, thin, wide, long, key: JSON.stringify([s.halfSize, s.axes, s.radius]) };
  });
  const neighbors = broad.map((self) => {
    if (!self) return [];
    const { s, thin, wide } = self;
    return [-1, 1].map(
      (sign) =>
        broad
          .flatMap((other) => {
            if (!other || other === self || other.key !== self.key) return [];
            const d = sub(other.s.center, s.center),
              gap = sign * dot(d, s.axes[thin]) - 2 * s.halfSize[thin];
            if (
              gap <= 0 ||
              gap >= 2 * s.halfSize[wide] ||
              Math.abs(dot(d, s.axes[wide])) >= 2 * s.halfSize[wide]
            )
              return [];
            return [{ gap, d }];
          })
          .sort((a, b) => a.gap - b.gap)[0],
    );
  });
  const interior = new Map(),
    faceKey = (c) => JSON.stringify([c.owner, c.axes, c.signs]);
  if (ends === 'move')
    for (const c of charts) {
      const i = broad[c.owner] && c.free?.indexOf(broad[c.owner].long);
      if (i == null || i < 0 || !c.localBounds) continue;
      const key = faceKey(c),
        b = interior.get(key) ?? [Infinity, -Infinity];
      for (const x of c.localBounds.slice(2 * i, 2 * i + 2))
        if (x > -1 && x < 1) {
          b[0] = Math.min(b[0], x);
          b[1] = Math.max(b[1], x);
        }
      interior.set(key, b);
    }
  return (c) => {
    const self = broad[c.owner];
    if (!self || !c.axes || c.dead || !c.localBounds) return [c];
    const { s, thin, wide, long } = self,
      side = c.axes.indexOf(thin);
    if (side < 0) return [c];
    const peer = neighbors[c.owner][Number(c.signs[side] > 0)];
    if (!peer) return [c];
    const cuts = [c.localBounds.slice(0, 2), c.localBounds.slice(2)];
    let moved = false;
    for (const [i, axis] of c.free.entries()) {
      if (!((axis === long && ends) || (axis === wide && widths))) continue;
      const extent = s.halfSize[axis] - s.radius,
        shift = dot(peer.d, s.axes[axis]);
      const zs = axis === long ? [-extent + peer.gap, extent - peer.gap] : [-extent, extent];
      const [a, b] = cuts[i];
      if (axis === long && ends === 'move') {
        const limits = interior.get(faceKey(c));
        if (!limits || limits[0] >= limits[1]) continue;
        const lo = (shift + zs[0]) / extent,
          hi = (shift + zs[1]) / extent;
        if (!(lo > -1 && lo <= limits[0] && hi >= limits[1] && hi < 1)) continue;
        const warp = (x) =>
          x === -1 || x === 1 ? x : lo + ((hi - lo) * (x - limits[0])) / (limits[1] - limits[0]);
        cuts[i] = [warp(a), warp(b)];
        moved ||= cuts[i][0] !== a || cuts[i][1] !== b;
        continue;
      }
      for (const z of zs) {
        const x = (shift + z) / extent;
        if (x > a + 32 * Number.EPSILON && x < b - 32 * Number.EPSILON) cuts[i].push(x);
      }
    }
    if (!moved && cuts.every((v) => v.length === 2)) return [c];
    cuts.forEach((v) => v.sort((a, b) => a - b));
    return cuts[0]
      .slice(1)
      .flatMap((r, i) =>
        cuts[1].slice(1).map((t, j) => ({ ...c, localBounds: [cuts[0][i], r, cuts[1][j], t] })),
      );
  };
}
