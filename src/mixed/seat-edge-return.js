// Joint pullback of one spherical return through a finite parallel receiver
// edge onto an axially uniform illuminated donor. The stationary interval is
// derived from the two domains. Remaining incidences are outside this term.
import { observed, exitMeasures } from './sphere-exit-measure.js';
import { conicRange, azimuthOnset } from './return-conic.js';
import { dot } from './geometry.js';
const pad = 2e-9;
function stationaryIncidences(ball, box, donor, k, work) {
  const r = ball.radius,
    eta = ball.m.ior,
    b = observed(box, ball.center).D,
    f = observed(donor, ball.center).D;
  if (Math.min(b[0], f[0]) <= r) throw new RangeError('receiver inside pupil');
  function root(j) {
    let l = 0,
      h = Math.PI / 2;
    for (let i = 0; i < 30; i++) {
      const m = (l + h) / 2,
        s = Math.sin(m);
      work.stationaryTests++;
      const derivative =
        2 -
        Math.cos(m) *
          ((2 * k) / Math.sqrt(eta * eta - s * s) +
            r / Math.sqrt(b[j] ** 2 - (r * s) ** 2) +
            r / Math.sqrt(f[j] ** 2 - (r * s) ** 2));
      if (derivative >= 0) h = m;
      else l = m;
    }
    return j ? l - pad : h + pad;
  }
  return [Math.max(0, root(1)), Math.min(Math.PI / 2, root(0))];
}
function admit(ball, field, rec, side, box, carrier, order) {
  return (
    field.depthAxis &&
    field.shutter &&
    field.axialUniformSupport &&
    field.sweepClear(ball, box) &&
    Number.isInteger(order) &&
    order >= 1 &&
    carrier.bindReceiver(rec, side, box, { passiveBound: true })?.status === 'clear'
  );
}
const counters = () => ({
  linear: 0,
  products: 0,
  unary: 0,
  stationaryTests: 0,
  edges: 0,
  otherSheets: 0,
  coneRoots: 0,
  remoteRoots: 0,
  outsideAxial: 0,
  outsideDepth: 0,
  otherAzimuth: 0,
  backward: 0,
  belowHorizon: 0,
  coveredBranches: 0,
  sections: 0,
  emptySections: 0,
  constantSigns: 0,
  implicitMargins: 0,
  axialPrimitives: 0,
  conditionalJacobians: 0,
  phaseValues: 0,
  phaseSlopes: 0,
});
export function seatEdgeReturn(ball, field, rec, side, box, carrier, order = 2, work = {}) {
  Object.assign(work, counters());
  if (!admit(ball, field, rec, side, box, carrier, order)) return;
  return conicComponent(
    ball,
    field,
    rec,
    side,
    box,
    carrier,
    order,
    stationaryIncidences(ball, box, field.box, order, work),
    work,
  );
}
// Max of the lower and min of the upper affine depth limits. The only
// incidence events are intersections of the active geometric lines.
function constrainedWidth(lit, cuts, j, depth) {
  const full = Math.min(depth[1] - depth[0], lit.sideWidths[0][j] + lit.sideWidths[1][j]);
  if (!cuts.length) return full;
  if (cuts.length === 1) {
    const c = cuts[0];
    return lit.exposed(c.c, c.m, c.below, j);
  }
  const lines = [{ c: depth[0], m: 0, below: false }, { c: depth[1], m: 0, below: true }, ...cuts];
  const events = [-1, 1];
  for (let i = 1; i < lines.length; i++)
    for (let k = 0; k < i; k++) {
      const a = lines[i],
        b = lines[k],
        d = a.m - b.m;
      if (!d) continue;
      const t = (b.c - a.c) / d;
      if (t > -1 && t < 1) events.push(t);
    }
  events.sort((a, b) => a - b);
  let sum = 0;
  for (let i = 1; i < events.length; i++) {
    const m = (events[i] + events[i - 1]) / 2,
      s = (events[i] - events[i - 1]) / 2;
    let l = lines[0],
      h = lines[1];
    const value = (a) => a.c + m * a.m;
    for (const a of cuts)
      if (a.below) {
        if (value(a) < value(h)) h = a;
      } else if (value(a) > value(l)) l = a;
    if (s <= 0 || value(l) >= value(h)) continue;
    const w = lit.exposed(value(h), s * h.m, true, j) - lit.exposed(value(l), s * l.m, true, 1 - j);
    sum += s * Math.max(0, w);
  }
  return Math.max(0, Math.min(full, sum + (j ? 1 : -1) * 2e-10));
}
function regionRead(box, normal, base, terms) {
  return (p, wo) => {
    if (
      p?.length !== 3 ||
      wo?.length !== 3 ||
      !wo.every(Number.isFinite) ||
      !p.every((v, i) => v >= box[i][0] && v <= box[i][1])
    )
      return;
    if (dot(wo, normal) <= 0)
      return [
        [0, 0, 0],
        [0, 0, 0],
      ];
    const out = [base[0].slice(), base[1].slice()];
    if (terms.length) {
      const q = p.map((v, i) =>
        box[i][0] === box[i][1] ? 0 : (2 * (v - box[i][0])) / (box[i][1] - box[i][0]) - 1,
      );
      for (const term of terms) term(q, out);
    }
    return out;
  };
}
export function combineReturnPrograms(pieces, box, normal) {
  const zero = () => [
      [0, 0, 0],
      [0, 0, 0],
    ],
    base = zero(),
    whole = zero(),
    terms = [];
  for (const p of pieces) {
    for (let j = 0; j < 2; j++)
      for (let c = 0; c < 3; c++) {
        base[j][c] += p.base[j][c];
        whole[j][c] += p.whole[j][c];
      }
    terms.push(...p.terms);
  }
  const read = regionRead(box, normal, base, terms);
  read.whole = whole;
  read.work = pieces.map((p) => p.work);
  return read;
}
function conicComponent(ball, field, rec, side, box, carrier, order, incidence, work, imageCount) {
  const lines = carrier.lineGeometry;
  try {
    const a = conicRange(ball, field, rec, side, box, order, incidence, work, imageCount);
    const { J, C, x, y, z, Y, hat, ct, sn, u } = a;
    if (Math.abs(rec.n[y]) !== 1 || field.normal[y] !== 1) throw new RangeError('nonparallel support');
    const { constant: K, range: R, sub, plus, mul, div, times } = J;
    const low = (q) => q.c - q.r,
      high = (q) => q.c + q.r;
    const H = K(rec.center[y] - C[y]),
      uy = mul(u, hat[y]),
      uyDen = (h) => sub(mul(h, sn), uy);
    const hPlane = uyDen(H),
      fPlane = uyDen(Y);
    function project(value, axis, from, to) {
      if (from === to) return value;
      return div(plus(mul(uyDen(to), value), mul(mul(u, hat[axis]), sub(from, to))), uyDen(from));
    }
    if (
      !(
        rec.center[y] > field.box[y][0] &&
        ((low(hPlane) > 0 && low(fPlane) > 0) || (high(hPlane) < 0 && high(fPlane) < 0))
      )
    )
      throw new RangeError('unordered planes');
    const branches = [],
      paths = a.paths();
    let middle;
    function centralMargin(sign, end, plane, sense) {
      // A connected candidate domain with no zero of the edge predicate
      // has a constant sign. Certify that sign at its centre with a
      // zero-width Taylor enclosure, even if the wide model is ill-conditioned.
      if (!middle) {
        const mid = (b) => b.map(([l, h]) => [(l + h) / 2, (l + h) / 2]);
        const strip = { ...field, box: field.box.map((v, i) => (i === x ? mid([v])[0] : v)) };
        middle = conicRange(ball, strip, rec, side, mid(box), order, mid([incidence])[0], work);
      }
      work.constantSigns++;
      const m = middle,
        J = m.J,
        h = J.constant(plane.c),
        root = m.section(z, x, m.depth, m.Y).find((r) => r.sign === sign);
      if (!root) throw new RangeError('lost central conic root');
      const den = (t) => J.sub(J.mul(t, m.sn), J.mul(m.u, m.hat[y]));
      const q =
        plane === Y
          ? root.value
          : J.div(J.plus(J.mul(den(h), root.value), J.mul(J.mul(m.u, m.hat[z]), J.sub(m.Y, h))), den(m.Y));
      const r = J.range(J.times(J.sub(q, J.constant(end - C[z])), sense));
      if (r[0] > pad) return true;
      if (r[1] < -pad) return false;
      throw new RangeError('indeterminate sign at edge');
    }

    for (let p of paths) {
      if (
        !lines.blockers.some((b) => b.shape === rec && b.extended) &&
        (!p.P || low(p.P[y]) <= H.c + pad) &&
        !a.aboveParallelPlane(rec.center[y])
      )
        throw new RangeError('contact with cover');
      const insideAxial =
        low(p.F[z]) >= field.box[z][0] - C[z] + pad && high(p.F[z]) <= field.box[z][1] - C[z] - pad;
      const planePoint = (h) => p.F.map((q, i) => project(q, i, Y, h));
      const Q = planePoint(H);
      const edges = rec.sides.map((n, i) => {
        work.edges++;
        return plus(J.dot(Q, n), K(dot(n, C) - dot(n, rec.vertices[i])));
      });
      const active = edges.flatMap((e, i) => (low(e) <= pad ? [i] : []));
      if (!active.length) {
        work.coveredBranches++;
        continue;
      } // covered over the entire donor
      const singular = p.singular,
        constraints = [],
        c2 = mul(ct, ct);
      if (singular) {
        // First restrict visibility. At the caustic Q_z vanishes. On
        // either exposed side of the cover its distance from zero is at
        // least its signed value at that edge if Q_zz is negative.
        if (
          !lines.blockers.every((b) => b.shape === rec) ||
          high(sub(mul(hat[z], hat[z]), c2)) >= 0 ||
          !rec.sides.every((n, i) => Math.abs(n[z]) === 1 || (Math.abs(n[x]) === 1 && low(edges[i]) > pad))
        )
          throw new RangeError('azimuth tangency outside certified cover');
        const scale = div(hPlane, fPlane);
        let gradient = Infinity;
        const sides = new Set();
        for (const [i, n] of rec.sides.entries()) {
          if (Math.abs(n[z]) !== 1) continue;
          sides.add(n[z]);
          const end = K(rec.vertices[i][z] - C[z]);
          const axial = plus(plus(mul(hat[x], Q[x]), mul(hat[y], H)), mul(hat[z], end));
          const grad = times(sub(mul(hat[z], sub(axial, mul(u, sn))), mul(c2, end)), n[z]);
          gradient = Math.min(gradient, low(grad));
        }
        if (sides.size !== 2 || gradient <= pad) throw new RangeError('caustic can meet cover crest');
        const floorDisc = gradient / (high(scale) * (Math.abs(ct.c) + ct.r));
        if (!(floorDisc > pad)) throw new RangeError('singular projected density');
        work.conditionalJacobians++;
        [p] = p.transport(floorDisc * (1 - 1e-9));
        if (!p) continue;
        p.gains[0] = [0, 0, 0];
      }
      // In either section, the signed partial derivative of the conic
      // at a simple root is sign*cos(theta)*sqrt(discriminant). Their
      // ratio determines which side of x_cut satisfies the edge locally.
      function restrict(end, plane, sense, margin, label, target = constraints) {
        function affineCut(margin) {
          // Bound the full edge predicate, even when the selected conic
          // section changes root. Its depth coefficient is in metres of
          // normalized input. The remainder stays inside the clip.
          work.implicitMargins++;
          const g = margin.g[4],
            depth = field.box[x],
            half = (depth[1] - depth[0]) / 2;
          if (Math.abs(g) < 1e-14) throw new RangeError('implicit edge independent of depth');
          const f = -half / g,
            base = (depth[0] + depth[1]) / 2 + f * margin.c;
          target.push({
            label,
            keepBelow: g < 0,
            base,
            slope: f * margin.g[3],
            g: margin.g.slice(0, 3).map((a) => f * a),
            error:
              Math.abs(f) * margin.e +
              pad * (1 + Math.abs(base) + Math.abs(f) * (Math.abs(margin.c) + margin.r)),
          });
          return true;
        }
        const H = K(end - C[z]);
        function implicit() {
          // A horizontal line through the crest cuts a concave conic.
          // Classify a root relative to the crest using the conic value
          // and its signed z derivative at the crest, before taking any root.
          const coef = sub(mul(hat[z], hat[z]), c2);
          if (high(coef) >= 0 || low(ct) <= 0) return affineCut(margin);
          const den = uyDen(Y),
            xNum = plus(mul(uyDen(plane), p.F[x]), mul(mul(u, hat[x]), sub(Y, plane)));
          const q = plus(
            mul(hat[x], xNum),
            mul(den, sub(plus(mul(hat[y], plane), mul(hat[z], H)), mul(u, sn))),
          );
          const grad = sub(mul(hat[z], q), mul(mul(c2, H), den));
          const d = low(den) > 0 ? grad : times(grad, -1);
          const length = plus(
            mul(xNum, xNum),
            mul(mul(den, den), sub(plus(mul(plane, plane), mul(H, H)), mul(u, u))),
          );
          const level = sub(mul(q, q), mul(c2, length));
          // p.sign positive is the left root (positive derivative).
          if (low(level) > pad) return -p.sign * sense > 0;
          if (low(d) > pad || high(d) < -pad) {
            const left = low(d) > 0;
            if (p.sign > 0 !== left) return -p.sign * sense > 0;
            const test = times(level, -p.sign * sense);
            if (low(test) > pad) return true;
            if (high(test) < -pad) return false;
            if (
              Math.abs(test.g[4]) > 1e-12 &&
              test.e / Math.abs(test.g[4]) < margin.e / Math.max(1e-30, Math.abs(margin.g[4]))
            )
              return affineCut(test);
          }
          return affineCut(margin);
        }
        if (singular) return implicit();
        const xAtPlane = project(p.F[x], x, Y, plane);
        let roots;
        try {
          roots = a.section(x, z, H, plane, R(xAtPlane));
        } catch (e) {
          if (e instanceof RangeError) return implicit();
          throw e;
        }
        const possible = [];
        for (const h of roots) {
          const xc = project(h.value, x, plane, Y);
          if (high(xc) < field.box[x][0] - C[x] - pad || low(xc) > field.box[x][1] - C[x] + pad) {
            work.outsideDepth++;
            continue;
          }
          const q = sub(plus(plus(mul(hat[x], h.value), mul(hat[y], plane)), mul(hat[z], H)), mul(u, sn));
          const branch = times(mul(ct, sub(mul(hat[z], q), mul(c2, H))), p.sign);
          // Test only roots reachable at the finite donor depths.
          const limitedQ = sub(
            plus(plus(mul(hat[x], xAtPlane), mul(hat[y], plane)), mul(hat[z], H)),
            mul(u, sn),
          );
          const limited = times(mul(ct, sub(mul(hat[z], limitedQ), mul(c2, H))), p.sign);
          if (Math.min(high(branch), high(limited)) < -pad) {
            work.otherAzimuth++;
            continue;
          }
          if (Math.max(low(branch), low(limited)) <= pad) return implicit();
          // h.sign describes the other conic section at the plane.
          // Project back with the positive homothety about the cone apex.
          const cut = plus(xc, K(C[x]));
          possible.push({
            label,
            keepBelow: sense * h.sign * p.sign > 0,
            base: cut.c,
            slope: cut.g[3],
            g: cut.g.slice(0, 3),
            error: cut.e + Math.abs(cut.g[4]) + pad,
          });
        }
        if (!possible.length) {
          if (Math.abs(margin.c) <= margin.e + pad) return centralMargin(p.sign, end, plane, sense);
          return margin.c > 0;
        }
        if (possible.length !== 1) return implicit();
        target.push(possible[0]);
        return true;
      }
      if (!insideAxial) {
        let present = true;
        for (const j of [0, 1]) {
          const end = field.box[z][j],
            sense = j ? -1 : 1,
            m = times(sub(p.F[z], K(end - C[z])), sense);
          if (low(m) <= pad && !restrict(end, Y, sense, m, 'donor ' + j)) {
            present = false;
            break;
          }
        }
        if (!present) continue;
      }
      if (edges.some((e) => high(e) < -pad) && lines.blockers.every((b) => b.shape === rec)) {
        branches.push({ constraints, gains: p.gains, averaged: p.averaged });
        continue;
      }
      if (active.length > 1 || Math.abs(rec.sides[active[0]][x]) === 1) {
        if (!lines.blockers.every((b) => b.shape === rec))
          throw new RangeError('another sheet at multiple seat edges');
        const blocked = [];
        let intersects = true;
        for (const i of active) {
          const n = rec.sides[i],
            v = rec.vertices[i];
          if (Math.abs(n[z]) === 1) {
            if (!restrict(v[z], H, n[z], edges[i], 'seat ' + i, blocked)) {
              intersects = false;
              break;
            }
          } else if (Math.abs(n[x]) === 1) {
            const cut = plus(project(K(v[x] - C[x]), x, H, Y), K(C[x]));
            blocked.push({
              label: 'seat ' + i,
              keepBelow: n[x] < 0,
              base: cut.c,
              slope: cut.g[3],
              g: cut.g.slice(0, 3),
              error: cut.e + Math.abs(cut.g[4]) + pad,
            });
          } else throw new RangeError('oblique seat edge');
        }
        if (!intersects || blocked.length)
          branches.push({
            constraints,
            blocked: intersects ? blocked : undefined,
            gains: p.gains,
            averaged: p.averaged,
          });
        continue;
      }
      const index = active[0],
        inward = rec.sides[index],
        end = rec.vertices[index][z];
      if (Math.abs(inward[z]) !== 1) throw new RangeError('transverse seat edge');
      // Other sheets below and behind this crest cannot intercept an escaping
      // ray. For any other sheet use its finite extent over its physical height.
      for (const shape of new Set(lines.blockers.map((b) => b.shape))) {
        if (shape === rec) continue;
        work.otherSheets++;
        if (
          low(times(p.d[z], -inward[z])) > pad &&
          shape.vertices.every((v) => v[y] <= rec.center[y] && (v[z] - end) * inward[z] >= 0)
        )
          continue;
        const bounds = C.map((c, k) => [
          Math.min(...shape.vertices.map((v) => v[k] - c)),
          Math.max(...shape.vertices.map((v) => v[k] - c)),
        ]);
        if (bounds[y][0] > high(p.P[y]) + pad || bounds[y][1] < Y.c - pad) continue;
        const endpoints = bounds[y].map((h) => planePoint(K(h)));
        if (
          ![x, z].some(
            (i) =>
              endpoints.every((q) => low(q[i]) > bounds[i][1] + pad) ||
              endpoints.every((q) => high(q[i]) < bounds[i][0] - pad),
          )
        )
          throw new RangeError('another possible sheet ' + shape.index);
      }
      if (restrict(end, H, -inward[z], times(edges[index], -1), 'seat ' + index))
        branches.push({ edge: index, edgePlane: end, constraints, gains: p.gains, averaged: p.averaged });
    }
    const normal = rec.n.map((v) => (side ? -v : v));
    function outgoing(t, shift, spectrum, prepared) {
      if (spectrum?.length !== 3 || !spectrum.every((v) => Number.isFinite(v) && v >= 0)) return;
      const bound = prepared ?? field.measure.at(t, shift);
      if (!bound?.prepareExposed) return;
      const lit = { ...bound, exposed: bound.prepareExposed() };
      const stats = {
        survivingCuts: 0,
        rejectedCuts: 0,
        constantWidths: 0,
        varyingWidths: 0,
        polynomialTerms: 0,
        polynomialPieces: 0,
      };
      const depth = field.box[x],
        range = incidence[1] - incidence[0];
      function widthProgram(constraints, j, swept = false) {
        let empty = false;
        const cuts = [];
        const support = lit.exposed.support.flat();
        for (const c of constraints) {
          const spread = c.g.reduce((v, g) => v + Math.abs(g), 0),
            sign = c.keepBelow === Boolean(j) ? 1 : -1;
          const base = c.base + sign * (c.error + (swept ? Math.abs(c.slope) : 0)),
            slope = swept ? 0 : c.slope;
          const r = spread + Math.abs(slope) + pad,
            lo = base - r,
            hi = base + r;
          if (!support.length || support.every(([l, h]) => (c.keepBelow ? l >= hi : h <= lo))) {
            empty = true;
            break;
          }
          if (support.every(([l, h]) => (c.keepBelow ? h <= lo : l >= hi))) {
            stats.rejectedCuts++;
            continue;
          }
          stats.survivingCuts++;
          // If the threshold stays in a genuinely dark gap its movement
          // cannot affect any source contribution on either side.
          const gap = support.every(([l, h]) => h <= lo || l >= hi);
          cuts.push({
            c: base,
            m: gap ? 0 : slope,
            below: c.keepBelow,
            g: gap ? [0, 0, 0] : c.g,
            spread: gap ? 0 : spread,
            sign,
          });
        }
        if (empty) {
          stats.constantWidths++;
          return { fixed: 0 };
        }
        const fixed = cuts.every((c) => c.spread === 0);
        const width = (cs) => constrainedWidth(lit, cs, j, depth);
        if (fixed) {
          stats.constantWidths++;
          return { fixed: width(cuts) };
        }
        stats.varyingWidths++;
        const whole = width(cuts.map((v) => ({ ...v, c: v.c + v.sign * v.spread })));
        if (cuts.length === 1) {
          const c = cuts[0],
            law = lit.exposed.compile(c.c - c.spread - pad, c.c + c.spread + pad, c.m, c.below, j);
          stats.polynomialTerms += law.terms;
          stats.polynomialPieces += law.events;
          return { whole, read: (q) => law.evaluate(c.c + dot(c.g, q)) };
        }
        return {
          whole,
          read: (q) => width(cuts.map((v) => ({ c: v.c + dot(v.g, q), m: v.m, below: v.below }))),
        };
      }
      function mask(b, j, swept = false) {
        const donor = widthProgram(b.constraints, j, swept);
        if (!b.blocked || donor.fixed === 0) return donor;
        const shadow = widthProgram([...b.constraints, ...b.blocked], 1 - j, swept);
        if (shadow.fixed === 0) return donor;
        const diff = (d, s) => Math.max(0, d - s);
        if (donor.fixed !== undefined && shadow.fixed !== undefined)
          return { fixed: diff(donor.fixed, shadow.fixed) };
        return {
          whole: diff(donor.fixed ?? donor.whole, shadow.fixed ?? shadow.whole),
          read: (q) => diff(donor.fixed ?? donor.read(q), shadow.fixed ?? shadow.read(q)),
        };
      }
      const base = [
          [0, 0, 0],
          [0, 0, 0],
        ],
        whole = base.map((v) => v.slice()),
        live = [];
      for (const b of branches)
        for (const j of [0, 1]) {
          const w = mask(b, j),
            e = j && b.averaged?.some((v, c) => v < b.gains[1][c]) ? mask(b, 1, true) : undefined;
          const factor = spectrum.map((s, c) => s * range * field.smoothRange[j][c]);
          const gain = factor.map((f, c) => f * b.gains[j][c]),
            avg = e && factor.map((f, c) => f * b.averaged[c]);
          function add(row, width, envelope) {
            for (let c = 0; c < 3; c++) row[c] += Math.min(gain[c] * width, e ? avg[c] * envelope : Infinity);
          }
          add(whole[j], w.fixed ?? w.whole, e && (e.fixed ?? e.whole));
          if (w.fixed !== undefined && (!e || e.fixed !== undefined)) add(base[j], w.fixed, e?.fixed);
          else live.push((q, out) => add(out[j], w.fixed ?? w.read(q), e && (e.fixed ?? e.read(q))));
        }
      const read = regionRead(box, normal, base, live);
      read.base = base;
      read.terms = live;
      read.whole = whole;
      read.work = { ...stats, varyingTerms: live.length };
      return read;
    }
    return {
      order,
      incidence,
      branches,
      work,
      outgoing,
      bindEdit(geo) {
        const next = field.forGeometry(geo);
        return next && outgoing(next.sourceDisplacement, next.displacement, next.authoredSpectrum);
      },
    };
  } catch (e) {
    if (!(e instanceof RangeError)) throw e;
    work.decline = e.message;
  }
}

// Use the changing number of receiver-to-donor-corner solutions and the
// stationary scattering range as physical events. Every interval between
// them is tested just once. A decline records the first unresolved operand.
export function prepareReturnFamily(ball, field, rec, side, box, carrier, order = 2, work = {}, knownOrder) {
  if (!admit(ball, field, rec, side, box, carrier, order)) return;
  work.phase = [];
  function images(domain) {
    const measures = exitMeasures(ball, { ...field, box: domain }, rec, side, box, [order]);
    if (!measures) return;
    work.phase.push(measures.stats);
    return measures.rows[0].branches.map((b) => [b.a, b.z]);
  }
  const domains = knownOrder ? knownOrder.branches.map((b) => [b.a, b.z]) : images(field.box);
  if (!domains) return;
  const incidenceWork = counters();
  const cuts = new Set(
    domains.length ? stationaryIncidences(ball, box, field.box, order, incidenceWork) : [],
  );
  work.stationaryTests = incidenceWork.stationaryTests;
  for (const [l, h] of domains) {
    cuts.add(l);
    cuts.add(h);
  }
  if (domains.length) {
    const k = field.depthAxis.findIndex((x) => x !== 0),
      m = field.normal.findIndex((x) => x !== 0),
      z = 3 - k - m;
    for (const x of field.box[k])
      for (const v of field.box[z]) {
        const corner = field.box.map((r, i) => (i === k ? [x, x] : i === z ? [v, v] : r));
        for (const ends of images(corner) ?? []) for (const a of ends) cuts.add(a);
      }
    // The possible meridians through a physical crest change at its finite
    // ends and at its angular extremum. Clip the edge to the pencil from
    // the whole ball to the donor before deriving those event bounds.
    const rise = rec.center[m] - field.box[m][0],
      lo = ball.center[m] - ball.radius,
      hi = ball.center[m] + ball.radius;
    const weights = [
      Math.max(0, Math.min(1, rise / (lo - field.box[m][0]))),
      Math.max(0, Math.min(1, rise / (hi - field.box[m][0]))),
    ];
    const xx = field.box[k].flatMap((f) =>
      [ball.center[k] - ball.radius, ball.center[k] + ball.radius].flatMap((b) =>
        weights.map((w) => f + w * (b - f)),
      ),
    );
    for (let i = 0; i < rec.vertices.length; i++) {
      const p = rec.vertices[i],
        q = rec.vertices[(i + 1) % rec.vertices.length];
      if (p[z] !== q[z]) continue;
      const l = Math.max(Math.min(p[k], q[k]), Math.min(...xx) - pad),
        h = Math.min(Math.max(p[k], q[k]), Math.max(...xx) + pad);
      if (l >= h) continue;
      const edge = p.map((v, j) => (j === k ? [l, h] : [v, v]));
      for (const ends of images(edge) ?? []) for (const a of ends) cuts.add(a);
    }
  }
  work.tangencyTests = 0;
  const edgeEvents = [...cuts].sort((a, b) => a - b);
  for (let i = 1; i < edgeEvents.length; i++) {
    const l = edgeEvents[i - 1],
      h = edgeEvents[i];
    if (domains.some(([a, b]) => l < b && h > a)) {
      for (const c of azimuthOnset(ball, field, box, order, [l, h], work)) cuts.add(c);
    }
  }
  const sorted = [...cuts].sort((a, b) => a - b),
    accepted = [],
    unresolved = [];
  work.attempts = [];
  for (let i = 1; i < sorted.length; i++) {
    const l = sorted[i - 1],
      h = sorted[i];
    if (!domains.some(([a, b]) => l < b && h > a)) continue;
    const w = counters(),
      incidence = [l, h],
      op = conicComponent(
        ball,
        field,
        rec,
        side,
        box,
        carrier,
        order,
        incidence,
        w,
        domains.filter(([a, b]) => a < h && b > l).length,
      );
    work.attempts.push({ incidence, ...w, branches: op?.branches.length });
    if (op) accepted.push(op);
    else unresolved.push(incidence);
  }
  const normal = rec.n.map((v) => (side ? -v : v));
  function outgoing(t, shift, spectrum) {
    if (unresolved.length || spectrum?.length !== 3 || !spectrum.every((v) => Number.isFinite(v) && v >= 0))
      return;
    const measure = field.measure.at(t, shift);
    if (!measure) return;
    const pieces = accepted.map((op) => op.outgoing(t, shift, spectrum, measure));
    if (pieces.some((p) => !p)) return;
    return combineReturnPrograms(pieces, box, normal);
  }
  return {
    order,
    accepted,
    unresolved,
    complete: !unresolved.length,
    work,
    domains,
    outgoing,
    bindEdit(g) {
      const f = field.forGeometry(g);
      return f && outgoing(f.sourceDisplacement, f.displacement, f.authoredSpectrum);
    },
  };
}
