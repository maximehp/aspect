// A plane crossing is linear in exterior direction and conserved line
// moment. On the entire orbit each finite edge is thus one sinusoid.
import { interval as I, add, mul, div, sqrt, pi, angle, beerEnclosure } from '../elementary-interval.js';
import { coordinates } from './phase-coordinates.js';
import { rotationSheetDrive } from './rotation-sheet-drive.js';
import { solarSheetRotation } from './solar-sheet-rotation.js';
import { crossQ, dotQ, divQ, subQ, exact } from '../authored-scalar.js';
import { sheetChart } from '../sheet-geometry.js';
import { rotationAperture, rotationOverlap } from './rotation-aperture.js';
const zero = I(0),
  one = I(1),
  tau = mul(I(2), pi),
  full = [[0, 1]];
const neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b)),
  sq = (x) => mul(x, x);
const clamp = (x) => x.map((v) => Math.min(1, Math.max(0, v)));
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), zero);
const cross = (a, b) =>
  a.map((_, i) => {
    const j = (i + 1) % 3,
      k = (i + 2) % 3;
    return sub(mul(a[j], b[k]), mul(a[k], b[j]));
  });
const unit = (a) => {
  const l = sqrt(dot(a, a));
  if (l[0] > 0) return a.map((x) => div(x, l));
};
const linear = (a, x, b, y) => x.map((v, j) => add(mul(a, v), mul(b, y[j])));
export function phase(y, x) {
  // Divide by the larger component. A nominally zero coefficient can
  // carry subnormal outward padding whose reciprocal overflows.
  if (y[0] > Math.max(-x[0], x[1])) return sub(I(0.25), div(angle(div(x, y)), tau));
  if (-y[1] > Math.max(-x[0], x[1])) return add(I(-0.25), div(angle(div(x, neg(y))), tau));
  if (x[0] > 0) return div(angle(div(y, x)), tau);
  if (x[1] < 0) return sub(I(0.5), div(angle(div(y, neg(x))), tau));
  if (y[0] > 0) return sub(I(0.25), div(angle(div(x, y)), tau));
  if (y[1] < 0) return add(I(-0.25), div(angle(div(x, neg(y))), tau));
}
function cut(arcs, [a, b, c], outer) {
  const radius = sqrt(add(sq(a), sq(b)));
  if (add(c, radius)[1] < 0) return [];
  if (sub(c, radius)[0] > 0) return arcs;
  const center = phase(b, a);
  if (!center || radius[0] <= 0) return outer ? arcs : [];
  const threshold = div(neg(c), radius)[outer ? 0 : 1];
  if (threshold <= -1) return outer || threshold < -1 ? arcs : [];
  if (threshold >= 1) return outer ? arcs : [];
  const width = phase(sqrt(sub(one, sq(I(threshold)))), I(threshold));
  if (!width?.every(Number.isFinite) || !center.every(Number.isFinite)) return outer ? arcs : [];
  const l = sub(center, width)[outer ? 0 : 1],
    h = add(center, width)[outer ? 1 : 0];
  const result = [];
  for (let j = -1; j <= 1; j++) {
    const lo = add(I(l), I(j))[outer ? 0 : 1],
      hi = add(I(h), I(j))[outer ? 1 : 0];
    for (const [x, y] of arcs)
      if (Math.min(y, hi) > Math.max(x, lo)) result.push([Math.max(x, lo), Math.min(y, hi)]);
  }
  return result;
}
function plane(chart, center, radius) {
  const { axisU, axisV } = chart,
    n = crossQ(axisU, axisV),
    n2 = dotQ(n, n);
  if (!n2.n) return;
  const offset = chart.center.map((x, j) => I(subQ(x, center[j])));
  let normal = unit(n.map(I));
  if (!normal) return;
  if (dot(normal, offset)[1] < 0) normal = normal.map(neg);
  const H = dot(normal, offset);
  const edges = [];
  for (const row of [crossQ(axisV, n), crossQ(n, axisU)]) {
    const v = row.map((x) => I(divQ(x, n2)));
    for (const axis of [v, v.map(neg)]) {
      const coeff = linear(add(one, dot(axis, offset)), normal, neg(H), axis);
      edges.push({ axis, coeff });
    }
  }
  return {
    normal,
    edges,
    offset,
    u: axisU.map(I),
    v: axisV.map(I),
    H,
    crossing: H[0] <= radius[1] ? H : undefined,
  };
}
// Every crossing, including the prompt reflection, lies in the pole's
// central plane. Strict corner signs either exclude the entire chart or
// identify the two half spaces that bound its intersection on that line.
// Edge order is +u,-u,+v,-v. Keep all constraints at uncertain contacts.
function meridianEdges({ offset, u, v, edges }, pole) {
  const center = dot(offset, pole),
    x = dot(u, pole),
    y = dot(v, pole);
  const positive = add(center, x),
    negative = sub(center, x);
  const signs = [add(positive, y), sub(positive, y), add(negative, y), sub(negative, y)].map(([l, h]) =>
    l > 0 ? 1 : h < 0 ? -1 : 0,
  );
  if (signs.includes(0)) return edges;
  const [a, b, c, d] = signs;
  if (a === b && a === c && a === d) return [];
  const crossing = [a !== b, c !== d, a !== c, b !== d];
  return edges.filter((_, i) => crossing[i]);
}
function union(arcs) {
  const result = [];
  for (const [l, h] of arcs.sort((a, b) => a[0] - b[0])) {
    const last = result.at(-1);
    if (last && last[1] >= l) last[1] = Math.max(last[1], h);
    else result.push([l, h]);
  }
  return result;
}
function subtract(arcs, mask) {
  for (const [l, h] of mask)
    arcs = arcs.flatMap(([a, b]) =>
      [
        [a, Math.min(b, l)],
        [Math.max(a, h), b],
      ].filter(([x, y]) => y > x),
    );
  return arcs;
}
function flags(predicates, cos, sin) {
  const values = predicates.map(([a, b, c]) => add(c, sub(mul(a, cos), mul(b, sin))));
  return [Number(values.every((x) => x[0] > 0)), Number(values.every((x) => x[1] >= 0))];
}

function intersect(a, b) {
  const result = [];
  for (const [x, y] of a)
    for (const [l, h] of b) {
      const left = Math.max(x, l),
        right = Math.min(y, h);
      if (right > left) result.push([left, right]);
    }
  return result;
}

// Project each physical chart once in the current meridian frame.
// Only the comparison with the selected terminal depends on its role.
function projectChart(chart, pole, n, tangent, first, next, cos, sin, moment, radius) {
  const edges = meridianEdges(chart, pole);
  if (!edges.length) return [];
  const { normal: h, crossing } = chart;
  const predicates = [[dot(h, first), dot(h, next), zero]];
  for (const { axis: v, coeff } of edges) {
    predicates.push([dot(coeff, first), dot(coeff, next), mul(radius, dot(cross(h, v), moment))]);
  }
  const cases = [predicates];
  if (crossing) {
    const a = dot(h, n),
      b = dot(h, tangent);
    predicates.push([
      neg(mul(radius, add(mul(a, cos), mul(b, sin)))),
      neg(mul(radius, sub(mul(b, cos), mul(a, sin)))),
      crossing,
    ]);
    cases.push(predicates.map((row) => row.map(neg)));
  }
  return cases.map((rows) => {
    const spans = [];
    return {
      hits: flags(rows, cos, sin),
      support(edge) {
        return (spans[edge] ??= rows.reduce((a, v) => (a.length ? cut(a, v, !!edge) : a), full));
      },
    };
  });
}
export function sphereRotationAperture(authored, law, windows, screens = []) {
  return rotationWindows(
    authored,
    law,
    windows.map(sheetChart),
    screens.map((w) => ({ chart: sheetChart(w) })),
  );
}

// A screen marked possible only removes guaranteed throughput. A screen
// marked certain only removes possible throughput. Together these let
// enclosing and inscribed physical solids bound curved silhouettes.
function prepareMask(authored, windows, screens, finite, medium, shared) {
  const radius = I(authored.radius);
  function geometry(w) {
    if (!shared) return plane(w, authored.center, radius);
    const key = [...w.center, ...w.axisU, ...w.axisV].map((x) => x.n + '/' + x.d).join(',');
    if (!shared.has(key)) shared.set(key, plane(w, authored.center, radius));
    return shared.get(key);
  }
  const planes = [...windows, ...screens.map((s) => s.chart)].map(geometry);
  if (planes.some((p) => !p)) return;
  const end = finite && planes[windows.length - 1];
  const windowCount = windows.length;
  const kinds = screens.map((s) => s.kind);
  if (end?.crossing && !medium) return;
  // Every admitted terminal crossing has positive normal speed. Height
  // along that normal therefore orders the entire intervening flight,
  // including on a meridian tangent to a screen. Only a straddling or
  // touching chart needs the direction-dependent depth comparison.
  const order =
    end &&
    planes.map(({ offset, u, v }) => {
      const height = sub(dot(end.normal, offset), end.H);
      const extent = (axis) => {
        const [l, h] = dot(end.normal, axis);
        return Math.max(-l, h);
      };
      const reach = add(I(extent(u)), I(extent(v)))[1];
      return height[0] > reach ? 1 : height[1] < -reach ? -1 : 0;
    });
  return (n, tangent, d, perp, cos, sin, moment = cross(n, d), projections) => {
    const first = linear(cos, d, sin, perp),
      next = linear(neg(sin), d, cos, perp);
    const arcs = [full, full],
      reflected = [1, 1];
    const pole = cross(n, tangent);
    for (const [i, { normal: h }] of planes.entries()) {
      const blocked = i >= windowCount;
      if (blocked && order?.[i] === 1) continue;
      const chart = planes[i];
      let section = projections?.get(chart);
      if (!section) {
        section = projectChart(chart, pole, n, tangent, first, next, cos, sin, moment, radius);
        projections?.set(chart, section);
      }
      // A receiving terminal accepts its centre-facing side only.
      const sides = end && i === windowCount - 1 ? section.slice(0, 1) : section;
      let depth;
      if (sides.length && blocked && end && !order[i]) {
        const v = end.normal,
          coeff = linear(end.H, h, neg(chart.H), v);
        depth = [dot(coeff, first), dot(coeff, next), mul(radius, dot(cross(h, v), moment))];
      }
      for (const e of [0, 1]) {
        const kind = blocked && kinds[i - windowCount];
        if ((kind === 'possible' && e === 1) || (kind === 'certain' && e === 0)) continue;
        const edge = blocked ? 1 - e : e;
        const mask = [];
        let hit = false;
        for (const [side, part] of sides.entries()) {
          const limit = depth && (side ? depth.map(neg) : depth);
          if (part.hits[edge] && (!limit || flags([limit], cos, sin)[edge])) hit = true;
          const support = part.support(edge);
          mask.push(...(limit && support.length ? cut(support, limit, !!edge) : support));
        }
        if (blocked ? hit : !hit) reflected[e] = 0;
        const accepted = union(mask);
        arcs[e] = blocked ? subtract(arcs[e], accepted) : intersect(arcs[e], accepted);
      }
      // The two screen envelopes can arrive in either order. A proof
      // of complete exclusion also clears any provisional lower credit.
      if (!arcs[1].length && !reflected[1]) {
        arcs[0] = [];
        reflected[0] = 0;
        break;
      }
    }
    if (!medium) return { first, next, arcs, reflected };
    const transmission = arcs.map((list) =>
      list.map((arc) => {
        const [x, y] = coordinates(arc);
        const a = sub(mul(cos, x), mul(sin, y)),
          b = add(mul(sin, x), mul(cos, y));
        const height = sub(end.H, mul(radius, dot(end.normal, linear(a, n, b, tangent))));
        const speed = dot(end.normal, linear(x, first, y, next));
        const distance = speed[0] > 0 ? div(height, speed) : [0, medium.far];
        return medium.sigma.map((sigma) => {
          const near = mul(I(medium.fraction ?? 0), distance)[0];
          const depth = mul(sigma, [Math.max(0, near), Math.min(medium.far, distance[1])]);
          return [
            medium.uncertain ? 0 : beerEnclosure(Math.max(0, depth[1]))[0],
            beerEnclosure(Math.max(0, depth[0]))[1],
          ];
        });
      }),
    );
    return { first, next, arcs, reflected, transmission };
  };
}

export function finiteRotationReceiver(authored, chart, screens, medium, law, id, shared) {
  const mask = prepareMask(authored, [chart], screens, true, medium, shared);
  if (mask && law)
    mask.fromSheet = (coefficients, { cosine = false } = {}) => {
      const drive = rotationSheetDrive(authored, chart, medium, coefficients, cosine);
      if (drive) return rotationRead(authored, law, mask, undefined, drive);
    };
  if (mask && law)
    mask.fromSun = (surface, emitter, options) => {
      if (surface?.id !== id) return;
      const supply = surface.illuminatedStrips?.(emitter, options);
      if (!supply?.strips.length) return;
      const drive = solarSheetRotation(
        authored,
        chart,
        medium,
        surface.side,
        supply.lamp,
        supply.strips,
        (part) => prepareMask(authored, [part], [], false),
      );
      if (!drive) return;
      const read = rotationRead(authored, law, mask, undefined, drive);
      read.terms = drive.terms;
      return read;
    };
  return mask;
}

// A separately prepared observer restricts outgoing lines on the same
// meridian. Its phase is free, including across a discontinuous opening.
export function rotationReceiver(authored, windows, screens = []) {
  return prepareMask(
    authored,
    windows.map(sheetChart),
    screens.map((w) => ({ chart: sheetChart(w) })),
    false,
  );
}
function overlap([a, b], [l, h]) {
  const x = Math.min(b, h),
    y = Math.max(a, l);
  return x > y ? sub(I(x), I(y)) : zero;
}
export function rotationWindows(authored, law, windows, screens = [], finite = false, supply, shared) {
  const mask = prepareMask(authored, windows, screens, finite, undefined, shared);
  if (mask) return rotationRead(authored, law, mask, supply);
}
const operand = Symbol('sphere input');
function rotationRead(authored, law, mask, supply, drive) {
  const input = { authored, law, mask, supply, drive };
  const read = orbitReader(authored, law, ({ bind, project }) => {
    const { value, integrate } = bind(input);
    value.collect = (receiver) => integrate(project(receiver));
    return value;
  });
  read[operand] = input;
  return read;
}

// A single physical orbit transports every supplied aperture. A new
// receiver intersects the same distribution and projects its own two
// masks once, independently of the number of incident fields.
export function composeRotation(readers) {
  const inputs = readers.map((read) => read?.[operand]);
  if (!inputs.length || inputs.some((x) => !x)) return;
  const { authored, law } = inputs[0];
  const same = (a, b) => a.n * b.d === b.n * a.d;
  if (
    inputs.some(
      (x) =>
        !same(authored.radius, x.authored.radius) ||
        authored.center.some((v, j) => !same(v, x.authored.center[j])) ||
        law.ior !== x.law.ior ||
        law.absorption.some((v, j) => v !== x.law.absorption[j]),
    )
  )
    return;
  return orbitReader(authored, law, ({ bind, project, gains, measure }) => {
    const terms = inputs.map(bind);
    return {
      values: terms.map((t) => t.value),
      measure,
      collect(receiver) {
        const masks = project(receiver);
        // Translation preserves uniform phase, even at a rational
        // resonance. The passive capacity needs no crossing word.
        const mass = (mask, c) =>
          mask.arcs[1].reduce((sum, [l, h], i) => {
            const width = sub(I(h), I(l));
            return add(sum, mul(width, mask.transmission?.[1][i][c] ?? one));
          }, zero);
        const band = (rows) =>
          rows.map(({ R, total }, c) =>
            Math.min(1, add(mul(R, mass(masks.frontMask, c)), mul(total, mass(masks.backMask, c)))[1]),
          );
        return {
          values: terms.map((t) => t.integrate(masks)),
          capacity: { s: band(gains[0]), p: band(gains[1]) },
        };
      },
    };
  });
}
function orbitReader(authored, law, consume) {
  const radius = I(authored.radius),
    index = I(law.ior),
    index2 = sq(index);
  function read(normal, outgoing) {
    if (![normal, outgoing].every((v) => v?.length === 3 && v.every(Number.isFinite) && v.some(Boolean)))
      return;
    const n = unit(normal.map(I)),
      wo = unit(outgoing.map(I));
    if (!n || !wo) return;
    const mu = clamp(dot(n, wo));
    if (mu[0] <= 0) return;
    // The backward ray has the opposite tangential component to wo.
    const N = normal.map(exact),
      W = outgoing.map(exact);
    let axis = crossQ(W, N);
    const axial = axis.every((x) => !x.n);
    if (axial) axis = crossQ(N, (Math.abs(n[0][0]) < 0.8 ? [1, 0, 0] : [0, 1, 0]).map(exact));
    const tangent = unit(crossQ(axis, N).map(I));
    if (!tangent) return;
    const s = axial ? zero : clamp(neg(dot(tangent, wo)));
    return evaluate(n, tangent, wo, s, mu, axial);
  }
  // At the near contact the normal is the perpendicular line offset
  // divided by radius plus mu times the outward viewing direction.
  // The pole and squared impact are rational even for an irrational hit.
  read.fromLine = (offset, outgoing) => {
    const W = outgoing,
      w2 = dotQ(W, W);
    if (!w2.n) return;
    const pole = crossQ(W, offset);
    const foot = crossQ(pole, W).map((x) => divQ(divQ(x, w2), authored.radius));
    const impact2 = dotQ(foot, foot);
    if (impact2.n >= impact2.d) return;
    const axial = !impact2.n,
      wo = unit(W.map(I));
    if (!wo) return;
    const s = axial ? zero : clamp(sqrt(I(impact2)));
    const mu = clamp(sqrt(I(subQ(exact(1), impact2))));
    const n = linear(one, foot.map(I), mu, wo);
    const axis = axial ? crossQ(W, (Math.abs(wo[0][0]) < 0.8 ? [1, 0, 0] : [0, 1, 0]).map(exact)) : pole;
    const a = unit(axis.map(I)),
      tangent = a && unit(cross(a, n));
    if (tangent && mu[0] > 0) return evaluate(n, tangent, wo, s, mu, axial);
  };
  function evaluate(n, tangent, wo, s, mu, axial, frame) {
    const t = div(s, index),
      ct = sqrt(sub(one, sq(t)));
    const cos = sub(mul(I(2), sq(t)), one),
      sin = mul(I(2), mul(t, ct)),
      turn = axial ? I(0.5) : phase(sin, cos);
    if (!turn?.every(Number.isFinite)) return;
    if (frame) {
      // The outward direction turns by -pi-2(alpha-beta). The difference
      // of Snell angles increases with impact. Evaluate its sine only at
      // the two physical endpoints, preserving cancellation at index one.
      const difference = s.map((v, e) => {
        const a = I(v),
          b = div(a, index);
        return clamp(sub(mul(a, sqrt(sub(one, sq(b)))), mul(b, sqrt(sub(one, sq(a))))))[e];
      });
      const x = sub(mul(I(2), sq(difference)), one);
      const y = mul(I(2), mul(difference, sqrt(sub(one, sq(difference)))));
      wo = linear(x, frame.d, y, frame.perp);
      frame.side = linear(neg(y), frame.d, x, frame.perp);
      n = linear(mu, wo, s, frame.side);
      tangent = linear(neg(s), wo, mu, frame.side);
    }
    const d = linear(mu, n, s, tangent),
      perp = linear(neg(s), n, mu, tangent);
    const projections = new Map();
    const maskArguments = frame
      ? [frame.n, frame.tangent, frame.d, frame.perp, one, zero, frame.moment, projections]
      : [n, tangent, d, perp, cos, sin, cross(n, d), projections];
    const chord = mul(I(2), mul(radius, ct));
    const attenuation = law.absorption.map((x) =>
      x ? clamp([beerEnclosure(mul(I(x), chord)[1])[0], beerEnclosure(mul(I(x), chord)[0])[1]]) : one,
    );
    function polarization(a) {
      const g = mul(index, ct);
      const T = law.ior === 1 ? one : clamp(div(mul(I(4), mul(a, g)), sq(add(a, g))));
      const R = law.ior === 1 ? zero : clamp(sub(one, T));
      return attenuation.map((A) => {
        const q = clamp(mul(R, A)),
          loss = add(T, mul(R, sub(one, A)));
        const total = loss[0] > 0 ? clamp(div(mul(sq(T), A), loss)) : [0, 1];
        return { R, q, total };
      });
    }
    const gains = [polarization(mu), polarization(mul(index2, mu))];
    const words = new Map();
    function project(receiver) {
      const side = frame?.side ?? linear(s, n, mu, tangent);
      const moment = frame?.moment.map(neg);
      const backMask = receiver(n, tangent, wo, side, one, zero, moment);
      // In source coordinates the external reflection has phase
      // receiverPhase-turn. Rotate the receiver start forward by turn.
      const frontMask = frame
        ? receiver(
            frame.n,
            frame.tangent,
            linear(mu, frame.n, neg(s), frame.tangent),
            linear(s, frame.n, mu, frame.tangent),
            one,
            zero,
            moment,
          )
        : receiver(n, tangent, wo, side, cos, sin);
      return { frontMask, backMask };
    }
    function bind({ mask, supply, drive }) {
      const sourceMask = mask(...maskArguments);
      const { arcs, reflected } = sourceMask;
      const mirror = !frame && supply && reflected[1] ? supply(n, d, perp) : undefined;
      const incoming =
        supply &&
        arcs.map((list) =>
          list.map((arc) => {
            const [x, y] = coordinates(arc);
            const a = sub(mul(cos, x), mul(sin, y)),
              b = add(mul(sin, x), mul(cos, y));
            return supply(
              frame ? linear(x, frame.n, y, frame.tangent) : linear(a, n, b, tangent),
              linear(x, sourceMask.first, y, sourceMask.next),
              linear(neg(y), sourceMask.first, x, sourceMask.next),
            );
          }),
        );
      function polarized(pol) {
        return gains[pol].map(({ R, q, total }, c) => {
          const radiance = [];
          const occupancy = arcs.map((list, e) => {
            let sum = zero,
              lit = zero;
            for (const [j, [l, h]] of list.entries()) {
              const mass = rotationAperture(turn, l, h, q, words);
              sum = add(sum, mass);
              if (incoming) lit = add(lit, mul(mass, incoming[e][j][pol][c]));
            }
            if (supply) {
              const direct = reflected[e] ? mul(R, mirror[pol][c]) : zero;
              radiance.push(!reflected[e] && !list.length ? 0 : Math.max(0, add(direct, mul(total, lit))[e]));
            }
            return list.length ? clamp(sum)[e] : 0;
          });
          const internal = occupancy[1] ? clamp(mul(total, occupancy)) : zero;
          const reflection = reflected[1] ? clamp(mul(R, reflected)) : zero;
          return {
            ...(supply && { radiance }),
            survival: clamp(add(R, total)),
            occupancy,
            internal,
            reflection,
            throughput:
              internal[1] && reflection[1]
                ? clamp(add(internal, reflection))
                : internal[1]
                  ? internal
                  : reflection,
          };
        });
      }

      const spatial = drive?.({
        ...sourceMask,
        maskArguments,
        moment: frame?.moment ?? cross(n, d),
        n,
        d,
        turn,
        gains,
        words,
        measure: frame?.measure,
      });
      function integrate({ frontMask, backMask }) {
        const target = backMask.arcs;
        if (spatial) return spatial.collect(frontMask, backMask);
        const front = frontMask.arcs;
        function band(pol) {
          return gains[pol].map(({ R, q, total }, c) => {
            const radiance = [];
            const throughput = arcs.map((list, e) => {
              let mass = zero,
                light = zero;
              for (const [j, arc] of list.entries()) {
                let direct = zero,
                  internal = zero;
                if (!front[e].length && !target[e].length) continue;
                for (const [i, other] of front[e].entries())
                  direct = add(direct, mul(overlap(arc, other), frontMask.transmission?.[e][i][c] ?? one));
                for (const [i, other] of target[e].entries())
                  internal = add(
                    internal,
                    mul(rotationOverlap(turn, arc, other, q, words), backMask.transmission?.[e][i][c] ?? one),
                  );
                // Rotation preserves phase measure and every exit is
                // passive. No receiver can collect more than this arc.
                const power = add(mul(R, direct), mul(total, internal));
                power[1] = Math.min(power[1], sub(I(arc[1]), I(arc[0]))[1]);
                mass = add(mass, power);
                if (incoming) light = add(light, mul(power, incoming[e][j][pol][c]));
              }
              if (incoming) radiance.push(Math.max(0, light[e]));
              return clamp(mass)[e];
            });
            const result = { throughput, ...(incoming && { radiance }) };
            if (frame)
              result.power = mul(frame.measure, incoming ? radiance : throughput).map((x) => Math.max(0, x));
            return result;
          });
        }
        return { target, front, s: band(0), p: band(1) };
      }

      const value = { turn, arcs };
      if (frame) value.measure = frame.measure;
      if (!frame)
        Object.assign(value, { reflected }, spatial ? spatial.point() : { s: polarized(0), p: polarized(1) });
      else if (spatial) value.reflected = reflected;
      return { value, integrate };
    }
    const result = consume({ bind, project, gains, measure: frame?.measure });
    projections.clear();
    return result;
  }
  // Parameterize oriented poles by longitude around an arbitrary axis
  // and sine latitude. Phase zero follows the projected axis at the
  // incoming exterior leg, keeping narrow emitters stationary as impact
  // varies. Haar line measure is r² s ds dPole dPhase (angles in radians).
  read.family = ({ axis, transverse, longitude, latitudeSine, impact }) => {
    if (
      ![axis, transverse].every((v) => v?.length === 3 && v.every(Number.isFinite)) ||
      ![longitude, latitudeSine, impact].every(
        (v) => v?.length === 2 && v.every(Number.isFinite) && v[0] < v[1],
      ) ||
      longitude[0] < 0 ||
      longitude[1] > 1 ||
      latitudeSine[0] < -1 ||
      latitudeSine[1] > 1 ||
      impact[0] < 0 ||
      impact[1] >= 1
    )
      return;
    const raw = axis.map(exact),
      pole = crossQ(raw, transverse.map(exact));
    const D = unit(raw.map(I)),
      U = unit(crossQ(pole, raw).map(I)),
      V = unit(pole.map(I));
    if (!D || !U || !V) return;
    const [x, y] = coordinates(longitude),
      z = latitudeSine;
    const perp = linear(x, U, y, V),
      normal = linear(neg(y), U, x, V);
    const d = linear(sqrt(sub(one, sq(z))), D, neg(z), normal);
    const s = impact,
      mu = sqrt(sub(one, sq(s)));
    const n = linear(mu, d, neg(s), perp),
      tangent = linear(s, d, mu, perp);
    const width = (v) => sub(I(v[1]), I(v[0]));
    const annulus = mul(I(0.5), mul(width(s), add(I(s[1]), I(s[0]))));
    const measure = mul(mul(sq(radius), sq(tau)), mul(annulus, mul(width(z), width(longitude))));
    const moment = linear(mul(s, z), D, mul(s, sqrt(sub(one, sq(z)))), normal);
    return evaluate(undefined, undefined, undefined, s, mu, false, { n, tangent, d, perp, measure, moment });
  };
  return read;
}
