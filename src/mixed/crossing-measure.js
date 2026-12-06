import { spatialSupply } from './spatial-landing.js';
// Positive area measure on an arbitrary subsequent rectangular cut.
// The four coordinates in the support belong to the SAME clear chord.
// Cancel overlapping physical products before applying attenuation.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { jointApertureMoments } from './reciprocal-aperture.js';
import {
  exposedDonors,
  exposedCrossing,
  jointMoments,
  retainJoint,
  jointLanding,
  readJoint,
  launchJoint,
} from './exposed-crossing.js';
const axes = [0, 1, 2],
  O = I(0),
  sub = (x, y) => add(x, [-y[1], -y[0]]);
const clip = (a, b) => a.map(([l, h], j) => [Math.max(l, b[j][0]), Math.min(h, b[j][1])]);
const contains = (p, b) => p.uv.every((j) => b[j][0] < b[j][1]);
const positive = (x) => (Number.isFinite(x[0]) ? Math.max(0, x[0]) : 0);
function union(windows, s, t, work) {
  const map = new Map();
  function addRow(Q, P, n) {
    if (!contains(s, Q) || !contains(t, P)) return true;
    const key = [...Q, ...P].join(','),
      weight = (map.get(key)?.weight ?? 0) + n;
    if (!Number.isSafeInteger(weight)) return false;
    if (weight) map.set(key, { Q, P, weight });
    else map.delete(key);
    return true;
  }
  const parts = [];
  for (const [x, y] of windows) {
    const delta = new Map();
    let exact = true;
    function change(Q, P, weight) {
      if (!contains(s, Q) || !contains(t, P)) return;
      const key = [...Q, ...P].join(',');
      weight += delta.get(key)?.weight ?? 0;
      if (!Number.isSafeInteger(weight)) exact = false;
      if (weight) delta.set(key, { Q, P, weight });
      else delta.delete(key);
    }
    change(x, y, 1);
    for (const { Q, P, weight } of map.values()) {
      work.intersections++;
      change(clip(Q, x), clip(P, y), -weight);
    }
    if (!exact) return [];
    for (const { Q, P, weight } of delta.values())
      if (!Number.isSafeInteger(weight) || !addRow(Q, P, weight)) return [];
    if (delta.size) parts.push({ box: y, rows: [...delta.values()] });
  }
  return parts;
}
export function crossingMeasure(volumes, sides, sigma) {
  const owners = new Map(sides.map((s) => [s.id + ',' + s.side, s]));
  let exposed;
  // Build the physical pair index only for a consumer of area.
  const index = new Map();
  function groups(target) {
    if (index.has(target)) return index.get(target);
    const result = new Map();
    for (const v of volumes ?? []) {
      const b = v.faces.find(({ p }) => p.id === target.id && p.side === target.side);
      if (!b) continue;
      for (const a of v.faces) {
        const p = a.p,
          q = b.p,
          s = owners.get(p.id + ',' + p.side);
        if (!s || p.id === q.id) continue;
        if (!result.has(s))
          result.set(s, {
            p,
            q,
            windows: [],
            g: {
              a: p.a,
              b: q.a,
              sign: q.sign,
              donorSign: p.sign,
              uv: p.uv,
              height: (P) => mul(I(p.sign), sub(P[p.a], I(p.plane))),
            },
          });
        result.get(s).windows.push([a.stop, b.stop]);
      }
    }
    index.set(target, result);
    return result;
  }
  // One retained physical aperture per receiver and source, independent
  // of spectral weights. Do not retain a sequence of observations.
  const current = new WeakMap();
  function mass(target, i, box, allowed, work, landings) {
    if (!box) return [0, 0, 0];
    if (!current.has(target)) current.set(target, new Map());
    const key = JSON.stringify([box, [...allowed].sort()]);
    let prior = current.get(target).get(i);
    if (prior?.key !== key) {
      const rows = [],
        total = integrate(target, i, box, allowed, work, rows);
      prior = { key, rows, total };
      current.get(target).set(i, prior);
    } else work.reused = (work.reused ?? 0) + 1;
    for (const r of prior.rows) landings.push(r);
    return prior.total;
  }
  function integrate(target, i, box, allowed, work, landings) {
    const corners = new Map();
    const total = [0, 0, 0];
    if (!box) return total;
    for (const [s, row] of groups(target)) {
      if (!allowed.has(s.id + ',' + s.side)) continue;
      const { p, q, g } = row,
        t = s.lamps[i].t;
      if (t.fields.length !== 1) continue;
      exposed ??= exposedDonors(sides);
      const sources = t.lit.concat(exposed(s, i, p));
      if (!sources.length) continue;
      row.parts ??= union(row.windows, p, q, work);
      for (const part of row.parts) {
        const extent = clip(box, part.box);
        if (!contains(q, extent)) continue;
        extent[q.a] = I(q.plane);
        const inputs = [];
        const power = axes.map(() => O),
          second = axes.map(() => O);
        for (const source of sources) {
          const terms = [];
          for (const window of part.rows) {
            work.tests++;
            const Q = clip(source.box, window.Q),
              P = clip(extent, window.P);
            if (!contains(p, Q) || !contains(q, P)) continue;
            Q[p.a] = I(p.plane);
            P[q.a] = I(q.plane);
            terms.push({ Q, P, weight: window.weight });
          }
          if (!terms.length) continue;
          const moments = jointMoments(p, q, source, terms, work);
          retainJoint(inputs, moments, source.unit);
          work.terms += terms.length;
          let areas;
          if (source.restrict) {
            work.exposedTerms = (work.exposedTerms ?? 0) + terms.length;
            areas = exposedCrossing(moments, sigma);
          } else {
            const v = jointApertureMoments(g, terms, work, corners);
            if (v?.mass[0] > 0 && v.length[1] >= 0) {
              const mean = div(v.length, v.mass);
              areas = sigma.map((s) => I(positive(mul(v.mass, beerEnclosure(mul(s, mean)[1])))));
            }
          }
          if (!areas) {
            work.declines++;
            continue;
          }
          for (const c of axes) {
            const area = areas[c];
            const light = mul(mul(I(source.unit[c]), I(target.color[c])), area);
            power[c] = add(power[c], light);
            second[c] = add(second[c], mul(light, div(area, I(p.a === q.a ? 2 : 1))));
          }
        }
        for (const c of axes) total[c] = positive(add(I(total[c]), I(positive(power[c]))));
        if (inputs.length || power.some((v) => v[0] > 0))
          landings?.push({ i, extent, power, second, inputs });
      }
    }
    return total;
  }
  function distance(x, y) {
    return sqrt(
      axes.reduce((d, j) => {
        const u = sub(x[j], y[j]),
          v = I(Math.max(-u[0], u[1]));
        return add(d, mul(v, v));
      }, O),
    );
  }
  mass.onto = (s, landings, id, sign, weights) => {
    const target = owners.get(id + ',' + sign);
    if (!target || id === s.id) return;
    const work = { tests: 0, linked: 0, jointBindings: 0, jointRows: 0 },
      groups = new Map();
    for (const v of volumes ?? []) {
      const from = v.faces.find((f) => f.p.id === s.id && f.p.side === s.side),
        to = v.faces.find((f) => f.p.id === id && f.p.side === sign);
      if (!from || !to) continue;
      for (const r of landings) {
        work.tests++;
        if (!from.p.uv.every((j) => r.extent[j][0] >= from.stop[j][0] && r.extent[j][1] <= from.stop[j][1]))
          continue;
        const key = r.extent.join(',');
        let group = groups.get(key);
        if (!group) {
          group = {
            cut: r.extent,
            from,
            to,
            stops: new Set(),
            used: new Set(),
            power: [0, 0, 0],
            color: s.color,
            inputs: [],
          };
          groups.set(key, group);
        }
        group.stops.add(to.stop);
        if (group.used.has(r)) continue;
        group.used.add(r);
        group.inputs.push({ input: r.inputs, weight: weights[r.i] });
        work.linked++;
        const a = to.p.a,
          b = from.p.a;
        const h = I(Math.max(0, mul(I(to.p.sign), sub(r.extent[a], I(to.p.plane)))[0]));
        const z = a === b ? null : r.extent[3 - a - b];
        for (const c of axes) {
          let m = mul(r.power[c], h);
          // A unit strip contributes density at most C (one half for
          // perpendicular faces). At fixed mass M and transverse width w,
          // filling nearest heights first costs at least M²/(2 C w)
          // above the minimum height. Each signed increment is positive
          // as a measure before this rearrangement.
          if (z) m = add(m, div(r.second[c], sub(I(z[1]), I(z[0]))));
          group.power[c] = positive(add(I(group.power[c]), mul(m, I(weights[r.i][c]))));
        }
      }
    }
    work.groups = groups.size;
    for (const group of groups.values()) {
      group.joint = jointLanding(group, target, sigma, work);
      work.jointRows += group.joint.length;
      delete group.inputs;
      delete group.used;
    }
    // Carry the same physical measure past this observation. For every
    // point Y in the landing, |x-Y|² <= 2 (|x-centre|² + radius²).
    // Distinct first products add. Windows for one product compete.
    function launch(flight) {
      const fields = [];
      for (const { cut, from, stops, power, joint } of groups.values()) {
        const center = cut.map(([l, h]) => I(l / 2 + h / 2)),
          r = distance(center, cut),
          v = I(mul(r, r)[1]);
        const height = { axis: from.p.a, sign: from.p.sign, plane: I(from.p.plane) };
        const rows = [];
        for (const box of stops) {
          rows.push(...launchJoint(joint, box));
          const d = distance(cut, box);
          const strength = axes.map((c) => {
            const T = beerEnclosure(mul(sigma[c], d)[1]);
            return positive(div(mul(mul(I(power[c]), I(target.color[c])), T), mul(I(4), pi)));
          });
          if (strength.some(Boolean)) rows.push({ box, height, center, v, gain: 1, power: strength });
        }
        if (rows.length) fields.push(spatialSupply(target, [rows, []], flight, sigma));
      }
      return fields;
    }
    function onward(fields, args) {
      const next = fields.map((f) => f.onto(...args)).filter(Boolean);
      if (!next.length) return;
      return {
        work: next.map((f) => f.work),
        count: next.reduce((n, f) => n + f.count, 0),
        lower(cell, counts) {
          const out = [0, 0, 0];
          for (const f of next) {
            const v = f.lower(cell, counts);
            if (!v) return;
            for (const c of axes) out[c] = positive(add(I(out[c]), I(v.first[c])));
          }
          return out;
        },
        onto(...more) {
          return onward(next, more);
        },
      };
    }
    let launched;
    return {
      work,
      count: groups.size,
      onto(flight, ...args) {
        return onward((launched ??= launch(flight)), args);
      },
      lower(cell, counts) {
        if (
          !Array.isArray(cell) ||
          cell.length !== 3 ||
          !cell.every((r) => Array.isArray(r) && r.length === 2 && r.every(Number.isFinite) && r[0] <= r[1])
        )
          return;
        const out = [0, 0, 0];
        for (const { cut, from, to, stops, power, joint } of groups.values()) {
          let active = false;
          for (const stop of stops) {
            if (counts) counts.crossingTests = (counts.crossingTests ?? 0) + 1;
            if (to.p.uv.every((j) => cell[j][0] >= stop[j][0] && cell[j][1] <= stop[j][1])) {
              active = true;
              break;
            }
          }
          if (!active) continue;
          const x = cell.slice();
          x[to.p.a] = I(to.p.plane);
          const H = mul(I(from.p.sign), sub(x[from.p.a], I(from.p.plane)));
          const d = distance(x, cut),
            q = mul(d, d);
          const gain = div(H, mul(pi, mul(q, q)));
          if (!(gain[0] > 0)) continue;
          if (counts) counts.crossingReads = (counts.crossingReads ?? 0) + 1;
          const shared = [0, 0, 0];
          for (const law of joint) {
            if (counts) counts.jointReads = (counts.jointReads ?? 0) + 1;
            shared[law.c] = readJoint(law, x);
          }
          for (const c of axes) {
            const T = beerEnclosure(mul(sigma[c], d)[1]);
            const light = mul(mul(I(power[c]), T), mul(I(target.color[c]), gain));
            out[c] = positive(add(I(out[c]), I(Math.max(shared[c], positive(light)))));
          }
        }
        return out;
      },
    };
  };
  return mass;
}

// Both fields may count the same histories. Carry both through a new
// opening before comparing them there, even if one lost at the parent.
export function compareCrossing(prior, crossing) {
  if (!crossing || !crossing.count) return prior;
  return {
    ...prior,
    count: (prior?.count ?? 0) + crossing.count,
    crossingWork: crossing.work,
    lower(cell, counts) {
      const x = prior?.lower(cell, counts);
      if (prior && !x) return;
      const y = crossing.lower(cell, counts);
      return x && y ? x.map((v, c) => Math.max(v, y[c])) : (x ?? y);
    },
    onto(...args) {
      const next = crossing.onto(...args);
      return compareCrossing(prior?.onto(...args), next);
    },
  };
}
