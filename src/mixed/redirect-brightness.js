// Excess above the maximum exterior redistribution brightness can only
// originate at a lamp or at an internal redistribution. Across a passive
// redirect the conditional brightness is a convex mixture. A maximum over
// physically compatible incoming links therefore covers every return.
// Straight transmission skips a plate. Reflection there is a separate
// alternative in the mixture, so keep unit gain on intermediate plates.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { depletedExcess } from './first-redirect-envelope.js';
import { reflectedBox, renewalReach } from './renewal-reach.js';
import { reflectedAdmission } from './flight-admission.js';
const axes = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const diff = (a, b) => a.map((x, j) => sub(x, b[j]));
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), I(0));
const scale = (a, b) => (a && b ? Math.min(a, b, mul(I(a), I(b))[1]) : 0);
const excess = (value, base) => (value > base ? Math.min(1, sub(I(value), I(base))[1]) : 0);
function distance(a, b) {
  const d = diff(a, b).map(([l, h]) => I(Math.max(0, l, -h)));
  return Math.max(0, sqrt(dot(d, d))[0]);
}
function planeTurn(g, a, b) {
  const height = (p) => dot(g.unit, diff(p, g.origin));
  const x = height(a),
    y = height(b);
  if ((x[0] > 0 && y[1] < 0) || (x[1] < 0 && y[0] > 0)) return false;
  // Reflect A and intersect the unfolded connector with the actual
  // finite chart. Uncertain coplanarity admits the whole relationship.
  const sum = add(x, y);
  if (sum[0] <= 0 && sum[1] >= 0) return true;
  const neg = (q) => [-q[1], -q[0]];
  const t = sum[0] > 0 ? div(x, sum) : div(neg(x), neg(sum));
  const image = a.map((v, j) => sub(v, mul(mul(I(2), x), g.unit[j])));
  return axes.every((j) => {
    const q = add(image[j], mul(t, sub(b[j], image[j])));
    return !(q[1] < g.box[j][0] || q[0] > g.box[j][1]);
  });
}

// A widest-path solve on physical owner pairs. Products are capped at
// one, so revisiting a settled link cannot increase its maximum.
export function settleBrightness(links, seed, gain, advance, ceilings) {
  const value = ceilings ? seed.map((x, j) => Math.min(x, ceilings[j])) : seed.slice(),
    done = new Set();
  for (;;) {
    let k = -1;
    for (let j = 0; j < links.length; j++)
      if (!done.has(j) && value[j] > 0 && (k < 0 || value[j] > value[k])) k = j;
    if (k < 0) return value;
    done.add(k);
    for (const j of links[k].next) {
      const next = advance ? advance(value[k], j) : scale(value[k], gain[j]);
      value[j] = Math.max(value[j], ceilings ? Math.min(next, ceilings[j]) : next);
    }
  }
}
// An isotropic launch is uniform in the absolute axial cosine. At
// each cosine take the brightest compatible exit, retaining all
// internal reflections. With no conserved axis the whole interval
// admits every exit. Endpoints below are physical Snell limits.
function levels(entries, axis) {
  const spans = entries.flatMap(({ target, value }) =>
    (target.bands[axis]?.interior ?? [[0, 1]]).map(([l, h]) => ({
      l: Math.max(0, l),
      h: Math.min(1, h),
      value,
    })),
  );
  const cuts = [...new Set([0, 1, ...spans.flatMap((s) => [s.l, s.h])])].sort((a, b) => a - b);
  return cuts.slice(1).map((h, i) => {
    const l = cuts[i];
    const value = spans.reduce((v, s) => (s.l < h && s.h > l ? Math.max(v, s.value) : v), 0);
    return { mass: sub(I(h), I(l)), value };
  });
}

// Above exterior ceiling G let Z cover every internal redistribution.
// Its incoming excess is at most max(Z,H) for a source-only reach H.
// Solve Z >= rho*(G + E[max(Z,H)]) - G. Each active set gives one
// affine inequality. A maximizing set is a prefix in brightness order.
export function isotropicExcess(rows, rho, G) {
  if (!(rho > G)) return 0;
  const loss = sub(I(1), I(rho));
  if (!(loss[0] > 0)) return excess(1, G);
  let mass = I(0),
    light = I(0),
    result = 0;
  for (const row of rows.sort((a, b) => b.value - a.value)) {
    if (!row.value) break;
    mass = add(mass, row.mass);
    light = add(light, mul(row.mass, I(row.value)));
    const drive = sub(mul(I(rho), light), mul(loss, I(G)));
    const charge = add(loss, mul(I(rho), mass));
    result = Math.max(result, div(drive, charge)[1]);
  }
  return Math.min(excess(rho, G), result);
}

// Remove a whole returning plane from the list of independent bright
// origins. Before the first prism visit the last outside owner is either
// direct or seen in that plane. A second consecutive reflection in the
// same plane is impossible. Other owners retain their full settled input.
function returningPorts(body, nodes, indices, emitters) {
  const index = (a, b) => indices.get(a.i + ',' + b.i);
  const ports = [];
  for (const plane of nodes) {
    if (!plane.g) continue;
    const axes = body.law.returningAxes?.(plane.g.chart);
    if (!axes?.length) continue;
    const image = (node) => body.law.target({ box: reflectedBox(node.box, plane.g) });
    const prior = nodes.filter((n) => n !== body && n !== plane && planeTurn(plane.g, n.box, body.box));
    ports.push({
      axes,
      id: plane.i,
      incoming: index(plane, body),
      lamps: emitters.map(image),
      prior: prior.map((n) => ({ index: index(n, plane), target: image(n) })),
      outgoing: nodes
        .filter((n) => n !== body)
        .map((n) => ({
          index: index(body, n),
          target: body.relays.find((r) => r.id === n.i).target,
        })),
    });
  }
  return ports;
}
function sharesAxis(a, b) {
  const overlaps = ([l, h], [x, y]) => l <= y && x <= h;
  return overlaps(a.exterior, b.exterior) || a.interior.some((x) => b.interior.some((y) => overlaps(x, y)));
}

export function redirectBrightness(planes, bodies, lamps, emitters, medium, reset, balance, donors) {
  const nodes = [...planes.map((p) => ({ ...p, box: p.g.box })), ...bodies];
  const links = [];
  const sigma = axes.map((c) => add(I(medium.absorption[c]), I(medium.scattering[c])));
  for (const a of nodes)
    for (const b of nodes)
      if (a !== b) {
        const gap = distance(a.box, b.box);
        const transmission = [];
        const gain = sigma.map((s, c) => {
          const tau = Math.max(0, mul(s, I(gap))[0]);
          transmission.push(Math.min(1, beerEnclosure(tau)[1]));
          return scale(a.color?.[c] ?? 1, transmission[c]);
        });
        links.push({ a, b, gain, transmission, next: [] });
      }
  const apertures = new Map(planes.map((p) => [p.g, reflectedAdmission(p.g)]));
  function permits(a, from, to, lampIndex) {
    if (a.g) return planeTurn(a.g, from.box, to.box) && apertures.get(a.g)(from, to);
    const target = (node) => a.relays.find((r) => r.id === node.i).target;
    const source = lampIndex === undefined ? target(from) : a.sources[lampIndex];
    return a.law.compatible(source.bands, target(to).bands);
  }
  for (const l of links)
    for (const [j, m] of links.entries()) {
      if (l.b === m.a && permits(l.b, l.a, m.b)) l.next.push(j);
    }
  const indices = new Map(links.map(({ a, b }, j) => [a.i + ',' + b.i, j]));
  const returns = new Map(bodies.map((b) => [b, returningPorts(b, nodes, indices, emitters)]));
  const ceilings = lamps.map((lamp, i) =>
    axes.map((c) => Math.min(balance?.rows[i].channels[c].peak ?? reset[c], lamp.envelope?.[c].outside ?? 1)),
  );
  const renewal = [];
  const rows = lamps.map((lamp, i) => {
    const reach = donors && renewalReach(planes, bodies, donors, medium, emitters[i], lamp, i);
    const direct = links.map(({ a, b }) => {
      if (lamp.first.find((f) => f.id === a.i)?.gate === false) return false;
      return permits(a, emitters[i], b, i);
    });
    return axes.map((c) => {
      const gains = links.map((l) => l.gain[c]);
      function solve(G) {
        const envelope = lamp.envelope?.[c],
          A = Math.min(G, envelope?.air ?? G);
        const directExcess = (node) => excess(envelope?.entries.find((e) => e.id === node.i)?.value ?? 1, G);
        const advance = (x, j) =>
          Math.min(
            scale(x, gains[j]),
            depletedExcess(x, G, A, links[j].a.color?.[c] ?? 1, links[j].transmission[c]),
          );
        const seed = direct.map((visible, j) => (visible ? advance(directExcess(links[j].a), j) : 0));
        const source = settleBrightness(links, seed, gains, advance);
        let ballistic;
        let internal = 0;
        for (const b of bodies) {
          if (!(b.scatter[c] > G) && !returns.get(b).length) continue;
          const entries = b.relays.map((r) => ({
            id: r.id,
            target: r.target,
            value: source[indices.get(r.id + ',' + b.i)],
          }));
          if (lamp.first.find((f) => f.id === b.i)?.gate !== false)
            entries.push({ target: b.sources[i], value: directExcess(b) });
          let bound = excess(b.scatter[c], G);
          for (let j = 0; b.isotropic && j < Math.max(1, b.sources[i].bands.length); j++)
            bound = Math.min(bound, isotropicExcess(levels(entries, j), b.scatter[c], G));
          for (const port of returns.get(b)) {
            const origins = entries.filter((e) => e.id !== port.id);
            origins.push({ target: port.lamps[i], value: seed[port.incoming] });
            for (const r of port.prior)
              origins.push({ target: r.target, value: advance(source[r.index], port.incoming) });
            for (const j of port.axes) {
              if (b.isotropic && bound)
                bound = Math.min(bound, isotropicExcess(levels(origins, j), b.scatter[c], G));
              for (const out of port.outgoing) {
                let peak = 0;
                for (const o of origins)
                  if (o.value > peak && sharesAxis(o.target.bands[j], out.target.bands[j])) peak = o.value;
                const limit = advance(peak, out.index);
                if (limit < source[out.index]) {
                  ballistic ??= source.slice();
                  ballistic[out.index] = Math.min(ballistic[out.index], limit);
                }
              }
            }
          }
          internal = Math.max(internal, bound);
        }
        // The cap constrains histories before redistribution only. Carry
        // it through every later link, then compete with internal supply.
        const other = links.map(({ a }, j) =>
          Math.max(ballistic ? 0 : seed[j], advance(Math.min(internal, excess(a.scatter?.[c] ?? 0, G)), j)),
        );
        const values = settleBrightness(links, other, gains, advance);
        if (!ballistic) return { internal, values };
        const directReach = settleBrightness(links, seed, gains, advance, ballistic);
        return { internal, values: values.map((v, j) => Math.max(v, directReach[j])) };
      }
      const prior = ceilings[i][c];
      let G = prior,
        field = solve(G);
      if (reach) {
        const absolute = (x) => Math.min(1, add(I(prior), I(x))[1]);
        const result = reach(
          c,
          absolute(field.internal),
          (a, b) => absolute(field.values[indices.get(a + ',' + b)]),
          (b) => lamp.envelope?.[c].entries.find((e) => e.id === b.i)?.value ?? 1,
        );
        renewal.push({ prior, ...result });
        if (result.peak < G) {
          G = ceilings[i][c] = result.peak;
          const next = solve(G);
          field = {
            internal: Math.min(next.internal, excess(absolute(field.internal), G)),
            values: next.values.map((x, j) => Math.min(x, excess(absolute(field.values[j]), G))),
          };
        }
      }
      if (G === reset[c]) return field;
      // Changing the comparison level can loosen a different internal
      // bound. Intersect absolute ceilings before changing origin.
      const old = solve(reset[c]);
      const translate = (x) => excess(add(I(reset[c]), I(x))[1], G);
      return {
        internal: Math.min(field.internal, translate(old.internal)),
        values: field.values.map((x, j) => Math.min(x, translate(old.values[j]))),
      };
    });
  });
  const summary = {
    renewal,
    balance,
    links: links.length,
    turns: links.reduce((v, l) => v + l.next.length, 0),
    internal: rows.map((row) => row.map((r) => r.internal)),
  };
  return {
    summary,
    reset: ceilings,
    internal: summary.internal,
    excess: (from, to, i, c) => rows[i][c].values[indices.get(from + ',' + to)],
  };
}
