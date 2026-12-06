// Project the complete emitting face onto a finite mirror as seen from
// every point of the receiving patch. Endpoint heights eliminate the
// projective denominator before forming the aperture inequalities.
import { sheetChart } from '../sheet-geometry.js';
import { axialMatteDomain } from './axial-matte-domain.js';
import { exact, addQ, subQ, mulQ, divQ, absQ, crossQ, dotQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { affineApertureMeasure } from './affine-aperture-measure.js';
const axes = [0, 1, 2],
  zero = exact(0);
const cmp = (a, b) => a.n * b.d - b.n * a.d;
const smaller = (a, b) => (cmp(a, b) < 0n ? a : b),
  larger = (a, b) => (cmp(a, b) > 0n ? a : b);
const abs = ([a, b]) => [Math.max(0, a, -b), Math.max(-a, b)];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const length = (a, b) => sqrt(a.map((v, j) => abs(sub(v, b[j]))).reduce((s, r) => add(s, mul(r, r)), I(0)));
const chartAt = (c, u, v) => c.center.map((x, j) => addQ(x, addQ(mulQ(u, c.axisU[j]), mulQ(v, c.axisV[j]))));
const boxOf = (points) =>
  axes.map((j) => [Math.min(...points.map((p) => p[j][0])), Math.max(...points.map((p) => p[j][1]))]);
const vertices = (box) =>
  Array.from({ length: 8 }, (_, i) => box.map((r, j) => r[(i >> j) & 1])).filter(
    (p, i, A) => A.findIndex((q) => q.every((x, j) => !cmp(x, p[j]))) === i,
  );
const weight = (r, a, b, e) => (r && a && b ? Math.max(0, mul(I(r), mul(I(a), I(b)))[e]) : 0);

export function matteMirrorCollector(
  room,
  mirrorIndex,
  mirror,
  programs,
  obstacles,
  index,
  side,
  patch,
  solar,
) {
  if (index === mirrorIndex) return;
  const domain = axialMatteDomain(room, index, side, patch);
  if (!domain) return;
  const { box, qbox, axis: a, sign: orientation, color } = domain,
    X = vertices(qbox);
  const n = crossQ(mirror.axisU, mirror.axisV),
    norm = dotQ(n, n);
  const reflect = (x) => {
    const t = divQ(
      mulQ(
        exact(2),
        dotQ(
          n,
          x.map((v, j) => subQ(v, mirror.center[j])),
        ),
      ),
      norm,
    );
    return x.map((v, j) => subQ(v, mulQ(t, n[j])));
  };
  const mm = (u, v) => chartAt(mirror, exact(u), exact(v));
  const centre = mm(0, 0),
    u = mm(1, 0),
    v = mm(0, 1);
  const mirrorTips = [-1, 1].flatMap((s) => [-1, 1].map((t) => mm(s, t)));
  const midpoint = qbox.map(([l, h]) => mulQ(exact(0.5), addQ(l, h)));
  const eyes = [midpoint, ...X].map((p) => ({ p, image: reflect(p) }));
  const imageTips = eyes.slice(1).map((e) => e.image.map(I)),
    images = boxOf(imageTips);
  const air = room.media[0];
  const inAir = (b) =>
    b.every(
      ([l, h], j) =>
        l >= I(subQ(exact(air.center[j]), exact(air.half[j])))[1] &&
        h <= I(addQ(exact(air.center[j]), exact(air.half[j])))[0],
    );
  const sigma = air.scattering.map((v, j) => add(I(v), I(air.absorption[j])));
  const rho = room.rectangles[mirrorIndex].material.reflectance;
  // At either endpoint, with the other fixed, the sign form is affine.
  // Its changes from the central observer attain their extremes at the
  // corners of the authored receiving patch and finite mirror.
  function relax(fn) {
    const rows = eyes.map((e) => {
      const b = fn(e, centre);
      return [b, subQ(fn(e, u), b), subQ(fn(e, v), b)];
    });
    const [base, ...rest] = rows;
    let lo = zero,
      hi = zero;
    for (const row of rest) {
      const d = row.map((q, j) => subQ(q, base[j])),
        w = addQ(absQ(d[1]), absQ(d[2]));
      lo = smaller(lo, subQ(d[0], w));
      hi = larger(hi, addQ(d[0], w));
    }
    return [lo, hi].map((q) => [addQ(base[0], q), base[1], base[2]]);
  }
  const chartBasis = [centre, u, v].map((m) => m.map(I)),
    eyeBasis = eyes.map((e) => e.image.map(I));
  // Each coefficient is rounded outwards. Its uncertainty multiplies
  // a chart coordinate of magnitude at most one. This preserves every
  // physical edge while bounding roundoff once, before clipping.
  function roundedLaw(fn, reflected = true) {
    const triples = (reflected ? eyeBasis : eyes.map((e) => e.p.map(I))).map((image) => {
      const f = chartBasis.map((m) => fn(image, m));
      return [f[0], sub(f[1], f[0]), sub(f[2], f[0])];
    });
    const slopes = triples[0].slice(1).map(([l, h]) => l + (h - l) / 2);
    let lo = Infinity,
      hi = -Infinity;
    for (const [c, a, b] of triples.slice(1)) {
      const error = add(abs(sub(a, I(slopes[0]))), abs(sub(b, I(slopes[1]))))[1];
      lo = Math.min(lo, sub(c, I(error))[0]);
      hi = Math.max(hi, add(c, I(error))[1]);
    }
    return [lo, hi].map((w) => [w, ...slopes].map(exact));
  }
  const horizon = relax(({ p }, m) => mulQ(exact(orientation), subQ(m[a], p[a])));
  const mirrorMass = affineApertureMeasure(mirror, [horizon[1]], box, a);
  const enclosing = (range, planes) =>
    affineApertureMeasure(
      mirror,
      planes.map((p) => p[range]),
      box,
      a,
    );
  const outgoingCuts = obstacles
    .filter((b) => b.receiver !== index && b.receiver !== mirrorIndex)
    .map((b) => {
      if (b.receiver === undefined) return { obstacle: b };
      const sh = sheetChart(room.rectangles[b.receiver]);
      return {
        obstacle: b,
        vertices: [
          [-1, -1],
          [1, -1],
          [1, 1],
          [-1, 1],
        ].map(([u, v]) => chartAt(sh, exact(u), exact(v))),
      };
    });
  const coneCache = new Map();
  // The silhouette of an authored convex sheet consists of the planes
  // through its edges and the real or unfolded observer. Every such
  // sign is affine in the mirror coordinates and affine in the observer.
  function screenCone(test, reflected) {
    if (coneCache.has(test)) return coneCache.get(test);
    const poly = test.vertices;
    if (!poly) return;
    const diff = (a, b) => a.map((v, j) => subQ(v, b[j]));
    const n = crossQ(diff(poly[1], poly[0]), diff(poly[2], poly[0]));
    const eyeSign = eyes.slice(1).map((e) => dotQ(n, diff(poly[0], reflected ? e.image : e.p)).n);
    const sign = eyeSign.every((q) => q > 0n) ? 1 : eyeSign.every((q) => q < 0n) ? -1 : 0;
    if (!sign) return;
    const normal = n.map(I),
      origin = poly[0].map(I);
    const height = (b) => b.reduce((sum, r, j) => add(sum, mul(normal[j], sub(r, origin[j]))), I(0));
    const laws = poly.map((v, i) => {
      const start = v.map(I),
        edge = diff(poly[(i + 1) % poly.length], v).map(I);
      return roundedLaw((eye, m) => {
        const x = start.map((r, j) => sub(r, eye[j]));
        const cross = x.map((_, j) =>
          sub(mul(x[(j + 1) % 3], edge[(j + 2) % 3]), mul(x[(j + 2) % 3], edge[(j + 1) % 3])),
        );
        const v = cross.reduce((s, r, j) => add(s, mul(r, sub(m[j], eye[j]))), I(0));
        return sign > 0 ? v : [-v[1], -v[0]];
      }, reflected);
    });
    const cone = { laws, height };
    coneCache.set(test, cone);
    return cone;
  }
  const edgesByDomain = new Map();
  function prepare({ d, screens }, strip) {
    if (!edgesByDomain.has(d)) edgesByDomain.set(d, new Map());
    const edges = edgesByDomain.get(d);
    if (strip)
      d = { ...d, box: strip.box, qbox: strip.box.map((r, i) => (i === d.axis ? d.qbox[i] : r.map(exact))) };
    const k = d.axis,
      s = exact(d.sign),
      plane = d.qbox[k][0];
    const h = (m) => mulQ(s, subQ(m[k], plane)),
      den = (e, m) => mulQ(s, subQ(e.image[k], m[k]));
    if (
      mirrorTips.every((m) => h(m).n <= 0n) ||
      mirrorTips.every((m) => eyes.every((e) => den(e, m).n <= 0n))
    )
      return;
    if (!edges.has('planes')) edges.set('planes', [horizon, relax((_, m) => h(m)), relax(den)]);
    const laws = edges.get('planes').slice();
    const cut = (coord, edge, upper) =>
      roundedLaw((image, m) => {
        const height = mul(I(d.sign), sub(m[k], I(plane))),
          forward = mul(I(d.sign), sub(image[k], m[k]));
        const v = add(mul(forward, sub(coord(m), I(edge))), mul(height, sub(coord(m), coord(image))));
        return upper ? [-v[1], -v[0]] : v;
      });

    for (const j of axes)
      if (j !== k)
        for (const [b, edge] of d.qbox[j].entries()) {
          const key = [j, b, edge.n, edge.d].join(',');
          if (!edges.has(key))
            edges.set(
              key,
              cut((m) => m[j], edge, b),
            );
          laws.push(edges.get(key));
        }
    if (!mirrorMass.mass[1]) return;
    const possible = enclosing(strip ? 0 : 1, laws);
    if (!possible.mass[1]) return;
    const certain = strip ? possible : enclosing(0, laws);
    function bundle(aperture) {
      if (!aperture.mass[1]) return;
      const tips = aperture.uv[0].flatMap((u) =>
        aperture.uv[1].map((v) =>
          axes.map((j) =>
            add(I(mirror.center[j]), add(mul(I(u), I(mirror.axisU[j])), mul(I(v), I(mirror.axisV[j])))),
          ),
        ),
      );
      const mirrorBox = boxOf(tips);
      // The coordinate extrema occur at pairs of vertices once the
      // denominator has a common sign. Enclose those few physical values.
      let donor = d.box;
      if (mul(I(d.sign), sub(images[k], mirrorBox[k]))[0] > 0) {
        const points = tips.flatMap((m) =>
          imageTips.map((e) => {
            const t = div(mul(I(d.sign), sub(m[k], I(plane))), mul(I(d.sign), sub(e[k], m[k])));
            return m.map((x, j) => (j === k ? I(plane) : add(x, mul(t, sub(x, e[j])))));
          }),
        );
        donor = boxOf(points).map(([l, h], j) => [Math.max(l, d.box[j][0]), Math.min(h, d.box[j][1])]);
      }
      if (donor.some(([l, h]) => l > h)) return;
      const distance = length(images, donor),
        inside = [box, mirrorBox, donor].every(inAir);
      const transmission = sigma.map((v, j) => {
        const tau = mul(v, distance);
        return [
          weight(rho[j], color[j], beerEnclosure(Math.max(0, tau[1]))[0], 0),
          weight(rho[j], color[j], inside ? beerEnclosure(Math.max(0, tau[0]))[1] : 1, 1),
        ];
      });
      let remaining = aperture.mass[0],
        blocked = 0;
      let masks = 0;
      for (const [tests, reflected] of [
        [screens, true],
        [outgoingCuts, false],
      ]) {
        const other = reflected ? donor : box,
          pts = reflected ? undefined : X.map((p) => p.map(I));
        for (const test of tests) {
          if (clearBoxFlight(mirrorBox, other, [test.obstacle], undefined, tips, pts)) continue;
          if (reflected && test(mirrorBox, other) === 0) continue;
          const cone = screenCone(test, reflected);
          if (!cone) {
            remaining = 0;
            continue;
          }
          const hm = cone.height(mirrorBox),
            ho = cone.height(other);
          if ((hm[0] > 0 && ho[0] > 0) || (hm[1] < 0 && ho[1] < 0)) continue;
          const between = (hm[0] > 0 && ho[1] < 0) || (hm[1] < 0 && ho[0] > 0);
          if (aperture === certain && remaining > 0) {
            const occult = enclosing(1, [...laws.map((row) => [row[0], row[0]]), ...cone.laws]).mass[1];
            if (occult) remaining = Math.max(0, sub(I(remaining), I(occult))[0]);
            masks++;
          }
          if (between && aperture === possible && !strip) {
            const inside = enclosing(0, [...laws.map((row) => [row[1], row[1]]), ...cone.laws]).mass[0];
            blocked = Math.max(blocked, inside);
            masks++;
          }
        }
      }
      return {
        donor,
        transmission,
        remaining,
        upper: Math.max(0, sub(I(aperture.mass[1]), I(blocked))[1]),
        masks,
      };
    }
    function solarMass(source, box) {
      const support = source.shutterSupport(),
        { x, z, shear, outer, dark } = support;
      const w = sub(box[z], mul(I(shear), box[x]));
      const view = [box[x], w];
      const misses = (r) => r.some(([l, h], j) => l >= view[j][1] || h <= view[j][0]);
      // A donor on a physical face has two tangents. In x,z-m*x each
      // finite shutter umbra is a rectangle with exact affine edges.
      const ruleCache = new Map();
      const bounds = (r) =>
        r.flatMap((pair, i) =>
          pair.map((v, b) => {
            const key = [i, b, v].join(',');
            if (!ruleCache.has(key)) {
              const coord = (p) => (i ? sub(p[z], mul(I(shear), p[x])) : p[x]);
              ruleCache.set(key, cut(coord, v, b));
            }
            return ruleCache.get(key);
          }),
        );
      if (misses(outer)) return { mass: 0, umbrae: 0 };
      const principal = [...laws, ...bounds(outer)],
        all = enclosing(1, principal);
      let possible = all.mass[1],
        umbras = 0;
      const disjoint = [];
      for (const r of dark) {
        if (
          !possible ||
          misses(r) ||
          disjoint.some((b) => b.every(([l, h], j) => l < r[j][1] && h > r[j][0]))
        )
          continue;
        const blocked = enclosing(0, [...principal, ...bounds(r)]).mass[0];
        if (!blocked) continue;
        possible = Math.max(0, sub(I(possible), I(blocked))[1]);
        disjoint.push(r);
        umbras++;
      }
      return { mass: possible, umbrae: umbras };
    }
    return {
      possible,
      certain,
      solarMass,
      outer: strip ? undefined : bundle(possible),
      inner: bundle(certain),
    };
  }
  const terms = programs.map((p) => prepare(p));
  const strips = terms.map((t, i) =>
    t?.outer
      ? solar[i].lit.flatMap((strip) => {
          if (strip.box.some(([l, h], k) => h < t.outer.donor[k][0] || l > t.outer.donor[k][1])) return [];
          const op = prepare(programs[i], strip);
          return op ? [{ strip, op }] : [];
        })
      : [],
  );
  const direct = terms.map((t, i) =>
    t?.outer
      ? solar[i].lamps.map((source) => ({
          source,
          ...t.solarMass(source, t.outer.donor),
          unit: source.preparedRange(t.outer.donor, [1, 1, 1])[1],
        }))
      : [],
  );
  function bind(fields, powers) {
    const bounds = [axes.map(() => 0), axes.map(() => 0)];
    const rows = terms.map((t, i) => {
      const rgb = [axes.map(() => 0), axes.map(() => 0)];
      if (t?.outer)
        for (const e of [0, 1]) {
          const term = e ? t.outer : t.inner;
          if (!term || (!e && !term.remaining)) continue;
          const L = fields[i].preparedRange(term.donor)[e];
          const mass = e ? term.upper : term.remaining;
          for (const j of axes) rgb[e][j] = weight(L[j], mass, term.transmission[j][e], e);
        }
      if (direct[i].length) {
        const residual = fields[i].preparedRange(
          t.outer.donor,
          new Set(direct[i].map((r) => r.source.gateGeometry)),
        )[1];
        for (const j of axes) {
          let total = weight(residual[j], t.outer.upper, t.outer.transmission[j][1], 1);
          for (const row of direct[i]) {
            const power = powers.get(row.source.emitter) ?? row.source.power;
            const term = weight(
              weight(row.unit[j], power[j], 1, 1),
              Math.min(t.outer.upper, row.mass),
              t.outer.transmission[j][1],
              1,
            );
            if (term) total = add(I(total), I(term))[1];
          }
          rgb[1][j] = Math.min(rgb[1][j], total);
        }
      }
      const lit = [0, 0, 0];
      for (const { strip, op } of strips[i])
        if (op.inner?.remaining) {
          const spectrum = powers.get(strip.emitter) ?? strip.power;
          for (const j of axes) {
            const v = weight(
              weight(strip.unit[j], spectrum[j], 1, 0),
              op.inner.remaining,
              op.inner.transmission[j][0],
              0,
            );
            if (v) lit[j] = Math.max(0, add(I(v), I(lit[j]))[0]);
          }
        }
      for (const j of axes) rgb[0][j] = Math.max(rgb[0][j], lit[j]);
      for (const e of [0, 1])
        for (const j of axes)
          if (rgb[e][j]) bounds[e][j] = Math.max(0, add(I(bounds[e][j]), I(rgb[e][j]))[e]);
      return {
        mass: t?.possible.mass ?? [0, 0],
        certain: t?.certain.mass ?? [0, 0],
        edges: t?.possible.edges ?? 0,
        visible: t ? [t.inner?.remaining ?? 0, t.outer?.upper ?? 0] : [0, 0],
        screenMeasures: (t?.inner?.masks ?? 0) + (t?.outer?.masks ?? 0),
        directSolar: direct[i].map(({ mass, umbrae }) => ({ mass, umbrae })),
        solarApertures: strips[i].length,
        positiveSolarApertures: strips[i].filter((r) => r.op.inner?.remaining).length,
        rgb,
      };
    });
    for (const j of axes) {
      const peak = Math.max(...fields.map((f) => f.bounds[1][j]));
      bounds[1][j] = Math.min(
        bounds[1][j],
        weight(weight(peak, rho[j], color[j], 1), mirrorMass.mass[1], 1, 1),
      );
    }
    return collectedField(domain, bounds, rows);
  }
  bind.spectral = (units, powers) => {
    const responses = units.map((u) => bind(u.fields, u.weights));
    return spectralField(
      domain,
      units.map(({ id, authored }) => ({ id, authored })),
      responses,
      powers,
    );
  };
  return bind;
}

function collectedField({ accepts, axis, sign }, bounds, rows) {
  return {
    bounds,
    rows,
    readPrepared(p, wo) {
      if (!accepts(p) || wo?.length !== 3 || !wo.every(Number.isFinite)) return;
      return wo[axis] * sign > 0
        ? bounds
        : [
            [0, 0, 0],
            [0, 0, 0],
          ];
    },
  };
}
// Each physical emitter drives its own positive, channel-diagonal
// response. The geometric integrals and these normalized gains survive
// arbitrary spectral edits, including entirely black sources.
function spectralField(domain, units, responses, initial) {
  function reweight(powers) {
    const spectra = units.map((u) => powers.get(u.id) ?? u.authored);
    function mix(terms) {
      return [0, 1].map((e) =>
        axes.map((j) =>
          terms.reduce((sum, term, i) => {
            const w = weight(term[e][j], spectra[i][j], 1, e);
            return w ? Math.max(0, add(I(sum), I(w))[e]) : sum;
          }, 0),
        ),
      );
    }
    const rows = responses[0].rows.map((row, j) => ({
      ...row,
      rgb: mix(responses.map((r) => r.rows[j].rgb)),
    }));
    const result = collectedField(domain, mix(responses.map((r) => r.bounds)), rows);
    result.withPowers = (changes) => {
      const next = new Map(powers);
      for (const { id } of units)
        if (changes.has(id)) {
          const v = changes.get(id);
          if (v?.length !== 3 || !v.every((x) => Number.isFinite(x) && x >= 0))
            throw TypeError('Invalid emitter spectrum');
          next.set(id, Array.from(v));
        }
      return reweight(next);
    };
    return result;
  }
  return reweight(initial);
}
