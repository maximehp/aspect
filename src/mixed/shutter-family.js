// A collinear family of equal rounded solids is one convex distance
// problem. In authored coordinates minimize over continuous displacement
// s along a and line depth along d. Only m=d cross a remains. A core
// point c attaining the minimum has m.c=clamp(m.o,-H,H), where
// H=sum h_i |m_i|. Project o-c perpendicular to d to recover s.
// Distance is convex in s, so only the two neighbours can block.
import { exact, addQ, subQ, mulQ, divQ, crossQ } from '../authored-scalar.js';
import { exactBoxGeometry } from '../rounded-box.js';
import { intersectsFamily } from './convex-shutter-support.js';
import { reuseSupport } from './shutter-certificate.js';
import { interval as I, add, mul, div } from '../elementary-interval.js';
const axes = [0, 1, 2],
  zero = exact(0),
  one = exact(1);
const uncertain = Symbol('ambiguous interval');
const signQ = (x) => (x.n < 0n ? -1 : x.n > 0n ? 1 : 0);
const exactOps = { number: exact, add: addQ, sub: subQ, mul: mulQ, div: divQ, sign: signQ };
const bounds = {
  number: I,
  add,
  sub: (x, y) => add(x, [-y[1], -y[0]]),
  mul,
  div,
  sign: ([l, h]) => {
    if (l > 0) return 1;
    if (h < 0) return -1;
    if (l === 0 && h === 0) return 0;
    throw uncertain;
  },
};
function compile(group, ops) {
  const { number, add, sub, mul, div, sign } = ops;
  const vec = (v) => v.map(number),
    diff = (x, y) => x.map((q, j) => sub(q, y[j])),
    scale = (v, k) => v.map((x) => mul(x, k));
  const dot = (x, y) => add(add(mul(x[0], y[0]), mul(x[1], y[1])), mul(x[2], y[2]));
  const cross = (x, y) =>
    axes.map((i) => {
      const j = (i + 1) % 3,
        k = (i + 2) % 3;
      return sub(mul(x[j], y[k]), mul(x[k], y[j]));
    });
  const z = number(zero),
    neg = (x) => sub(z, x),
    abs = (x) => (sign(x) < 0 ? neg(x) : x);
  const frame = group.axes.map(vec),
    local = (v) => frame.map((u) => dot(u, v));
  const h = vec(group.h),
    r = number(group.radius),
    r2 = mul(r, r),
    a = local(vec(group.axis));
  const center = vec(group.center),
    motion = vec(group.motion);
  const offsets = group.offsets.map(vec);
  const corners = Array.from({ length: 8 }, (_, i) => h.map((x, j) => (i & (1 << j) ? x : neg(x))));
  // Separating covectors of the projected core, then its vertex normal
  // cones. These polynomial signs include cylinder and spherical tangencies.
  function hits(o, d, D) {
    const w = cross(o, d);
    for (const i of axes) {
      const j = (i + 1) % 3,
        k = (i + 2) % 3;
      const gap = sub(abs(w[i]), add(mul(h[j], abs(d[k])), mul(h[k], abs(d[j]))));
      if (sign(gap) > 0 && sign(sub(mul(gap, gap), mul(r2, add(mul(d[j], d[j]), mul(d[k], d[k]))))) > 0)
        return false;
    }
    for (let i = 0; i < 8; i++) {
      const v = diff(o, corners[i]),
        depth = dot(v, d);
      if (
        axes.some((j) => {
          const s = sign(sub(mul(D, v[j]), mul(depth, d[j])));
          return i & (1 << j) ? s < 0 : s > 0;
        })
      )
        continue;
      const distance = cross(v, d);
      if (sign(sub(dot(distance, distance), mul(r2, D))) > 0) return false;
    }
    return true;
  }
  return (p, w, time, stats, range) => {
    const t = number(time),
      d = local(vec(w)),
      D = dot(d, d);
    const o = local(diff(diff(vec(p), center), scale(motion, t)));
    const offset = (i) => add(offsets[i][0], mul(t, offsets[i][1]));
    function test(i) {
      if (stats) stats.tests++;
      return hits(diff(o, scale(a, offset(i))), d, D);
    }
    if (offsets.length === 1) return test(0);
    const m = cross(d, a),
      den = dot(m, m);
    if (!sign(den)) return test(0);
    const corner = m.map((x, j) => (sign(x) < 0 ? neg(h[j]) : h[j]));
    const H = dot(m, corner),
      q = dot(m, o);
    const c =
      !sign(H) || sign(sub(q, H)) >= 0
        ? corner
        : sign(add(q, H)) <= 0
          ? corner.map(neg)
          : scale(corner, div(q, H));
    const numerator = dot(cross(d, diff(o, c)), m);
    let lo = 0,
      hi = offsets.length;
    while (lo < hi) {
      const mid = Math.floor((lo + hi) / 2);
      if (sign(sub(mul(offset(mid), den), numerator)) < 0) lo = mid + 1;
      else hi = mid;
    }
    const hit = lo > 0 && test(lo - 1) ? lo - 1 : lo < offsets.length && test(lo) ? lo : -1;
    if (hit < 0 || !range) return hit >= 0;
    // The blocked offsets form one interval. Intersect its discrete
    // endpoints with the common range of previous extremal connectors.
    let left = 0,
      right = hit;
    while (left < right) {
      const mid = Math.floor((left + right) / 2);
      if (test(mid)) right = mid;
      else left = mid + 1;
    }
    range[0] = Math.max(range[0], left);
    left = hit;
    right = offsets.length - 1;
    while (left < right) {
      const mid = Math.ceil((left + right) / 2);
      if (test(mid)) left = mid;
      else right = mid - 1;
    }
    range[1] = Math.min(range[1], left);
    return range[0] <= range[1];
  };
}
const diff = (x, y) => x.map((q, j) => subQ(q, y[j]));
const key = (x) => x.n + '/' + x.d;
const parallel = (x, y) => crossQ(x, y).every((q) => !q.n);
export function shutterFamily(rows) {
  const groups = [];
  for (const { shape, to } of rows) {
    const g = exactBoxGeometry(shape),
      motion = diff(exactBoxGeometry({ ...shape, center: to }).center, g.center);
    const signature = [...g.axes.flat(), ...g.halfSize, g.radius].map(key).join(',');
    let joined = false;
    for (const group of groups) {
      if (group.signature !== signature) continue;
      const delta = diff(g.center, group.center),
        speed = diff(motion, group.motion);
      const axis = group.offsets.length === 1 ? delta : group.axis;
      const k = axis.findIndex((x) => x.n);
      if (k < 0 || !parallel(delta, axis) || !parallel(speed, axis)) continue;
      const u = divQ(delta[k], axis[k]),
        v = divQ(speed[k], axis[k]);
      const i = group.offsets.findIndex(([x]) => subQ(x, u).n > 0n);
      const at = i < 0 ? group.offsets.length : i;
      const final = addQ(u, v);
      if (at > 0 && subQ(addQ(...group.offsets[at - 1]), final).n > 0n) continue;
      if (at < group.offsets.length && subQ(addQ(...group.offsets[at]), final).n < 0n) continue;
      group.axis = axis;
      group.offsets.splice(at, 0, [u, v]);
      joined = true;
      break;
    }
    if (!joined)
      groups.push({
        ...g,
        signature,
        motion,
        h: g.halfSize.map((x) => subQ(x, g.radius)),
        axis: [one, zero, zero],
        offsets: [[zero, zero]],
      });
  }
  const tests = groups.map((g) => ({ fast: compile(g, bounds), exact: compile(g, exactOps) }));
  return {
    sizes: groups.map((g) => g.offsets.length),
    reuse(state, certificate, corners) {
      return reuseSupport(state, certificate, corners, (g) => {
        const fast = compile(g, bounds),
          precise = compile(g, exactOps);
        return (p, d, t) => {
          try {
            return fast(p, d, t);
          } catch (error) {
            if (error !== uncertain) throw error;
            return precise(p, d, t);
          }
        };
      });
    },
    support(from, to, t, stats, certificate) {
      let possible = false;
      for (const [j, g] of groups.entries()) {
        if (!intersectsFamily(g, [...from, ...to], t, stats, certificate?.planes)) continue;
        possible = true;
        const range = [0, g.offsets.length - 1];
        // With both domains on opposite sides of all shutters, the
        // shadow of one convex owner is convex at either fixed endpoint.
        if (from.every((p) => to.every((q) => tests[j].exact(p, diff(q, p), t, stats, range)))) {
          if (certificate) certificate.blocker = { g, index: range[0] };
          return 'blocked';
        }
      }
      return possible ? 'unresolved' : 'clear';
    },
    blocked(p, d, t, stats) {
      return tests.some((test) => {
        const before = stats?.tests;
        try {
          return test.fast(p, d, t, stats);
        } catch (error) {
          if (error !== uncertain) throw error;
          if (stats) {
            stats.tests = before;
            stats.exact++;
          }
          return test.exact(p, d, t, stats);
        }
      });
    },
  };
}
