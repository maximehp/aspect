// Find one open ball whose entire volume sees the entire emitting rectangle
// through the pane. This is a positivity certificate for complete scattering.
// The volume is chosen before any receiver is supplied.
import { interval as I, add, mul, div, sqrt, hypotOne, beerEnclosure, pi } from '../elementary-interval.js';
import { illuminatedAirMass, angularAirMass } from './illuminated-air-mass.js';
import { emittingAirBall } from './emitting-air-ball.js';
import { sheetChart } from '../sheet-geometry.js';
import { exactBoxGeometry } from '../rounded-box.js';
import { crossQ, dotQ, absQ, divQ, addQ, subQ, mulQ, exact } from '../authored-scalar.js';
import { flightShadowMeasure } from './flight-shadow-measure.js';

const dims = [0, 1, 2],
  neg = (a) => [-a[1], -a[0]],
  sub = (a, b) => add(a, neg(b));
const norm = (row) => sqrt(row.reduce((s, a) => add(s, mul(a, a)), I(0)));
const mid = (a) => (a[0] + a[1]) / 2;
const extrema = (vertices) =>
  dims.map((j) => [Math.min(...vertices.map((v) => v[j][0])), Math.max(...vertices.map((v) => v[j][1]))]);
const rectangle = (r) => {
  const c = sheetChart(r);
  return [-1, 1].flatMap((u) =>
    [-1, 1].map((v) =>
      dims.map((j) => add(I(c.center[j]), add(mul(I(u), I(c.axisU[j])), mul(I(v), I(c.axisV[j]))))),
    ),
  );
};

export function obstacleBoxes(room, emitter, aperture) {
  const boxes = room.rectangles.flatMap((r, i) => {
    if (i === emitter || i === aperture) return [];
    const vertices = rectangle(r);
    const box = extrema(vertices);
    box.vertices = vertices;
    box.receiver = i;
    const chart = sheetChart(r);
    const axis=dims.find(j=>!chart.axisU[j].n&&!chart.axisV[j].n);
    if(axis!==undefined && [chart.axisU,chart.axisV].every(v=>v.filter(c=>c.n).length===1)){
      box.planeAxis=axis;
      box.onPlane=q=>q!==undefined&&subQ(chart.center[axis],q).n===0n;
      box.inner=box.map((_,j)=>[Math.min(...vertices.map(p=>p[j][1])),Math.max(...vertices.map(p=>p[j][0]))]);
    }
    if ([chart.axisU, chart.axisV].some((a) => a.filter((v) => v.n).length > 1)) {
      const n = crossQ(chart.axisU, chart.axisV),
        den = dotQ(n, n);
      if (den.n)
        box.local = {
          origin: chart.center.map(I),
          rows: [crossQ(chart.axisV, n), crossQ(n, chart.axisU)]
            .map((v) => v.map((x) => I(divQ(x, den))))
            .concat([n.map(I)]),
          limits: [
            [-1, 1],
            [-1, 1],
            [0, 0],
          ],
        };
    }
    return [box];
  });
  for (const s of room.solids ?? []) boxes.push(extrema(s.vertices.map((p) => p.map(I))));
  for (const b of room.roundedBoxes ?? []) {
    const { center, axes, halfSize, radius } = exactBoxGeometry(b);
    const dual = dims.map((j) => crossQ(axes[(j + 1) % 3], axes[(j + 2) % 3]));
    const det = dotQ(dual[0], axes[0]);
    if (!det.n) return;
    const ball = b.material?.kind === 'dielectric' && b.halfSize.every((v) => v === b.radius);
    const bounds = dims.map((j) => {
      const extent = ball
        ? radius
        : dims.reduce((s, i) => addQ(s, mulQ(halfSize[i], absQ(divQ(dual[i][j], det)))), exact(0));
      return [I(subQ(center[j], extent))[0], I(addQ(center[j], extent))[1]];
    });
    if(ball)bounds.sphere={centre:center.map(I),radius:I(radius)};
    const inverse = dual.map((column) => column.map((v) => I(divQ(v, det))));
    const core = halfSize.map((h) => I(subQ(h, radius)));
    // Inside the longitudinal core the full rounded transverse
    // section exists at every depth along that axis. Its projected
    // interval therefore also gives a sufficient interception test.
    // Decline at finite ends and for oblique extrusion axes.
    bounds.innerSection = (row, origin, axis, travel) => {
      if (ball || row[axis][0] !== 0 || row[axis][1] !== 0) return;
      const k = axes.findIndex((a) => a[axis].n && a.every((x, j) => j === axis || !x.n));
      if (k < 0 || axes.some((a, i) => i !== k && a[axis].n)) return;
      const depth = mul(I(axes[k][axis]), sub(travel, I(center[axis])));
      if (!(Math.max(-depth[0], depth[1]) < core[k][0])) return;
      const along = (v) => dims.reduce((s, i) => add(s, mul(v[i], row[i])), I(0));
      const shift = along(center.map((q, j) => sub(I(q), origin[j])));
      const v = inverse.map(along);
      const half = v.reduce(
        (s, x, i) => add(s, mul(core[i], I(Math.max(0, x[0], -x[1])))),
        mul(I(radius), norm(v)),
      );
      return add(shift, half)[0];
    };
    if (!ball) {
      bounds.coreDirections = inverse;
      // Rebase a varying line moment at the supporting core corner.
      // Its remaining support includes the full round radius and any
      // change of maximizing corner within the direction interval.
      bounds.relativeSupport = (row, parallel) => {
        const v = inverse.map((axis) =>
          axis === parallel ? I(0) : dims.reduce((s, j) => add(s, mul(row[j], axis[j])), I(0)),
        );
        let support = mul(I(radius), norm(v)),
          origin = center.map(I);
        for (const [i, t] of v.entries()) {
          const sign = t[0] + t[1] < 0 ? -1 : 1;
          const h = sign < 0 ? neg(core[i]) : core[i];
          origin = origin.map((x, j) => add(x, mul(h, inverse[i][j])));
          // h|t|-sign*h*t = 2h max(0,-sign*t), even across a
          // support switch. Avoid subtracting independent extrema.
          support = add(support, mul(core[i], I(2 * Math.max(0, sign < 0 ? t[1] : -t[0]))));
        }
        return { origin, support: support[1] };
      };

    }
    bounds.supportVector = (row, origin) => {
      const along = (v) => dims.reduce((s,i) => add(s,mul(v[i],row[i])),I(0));
      const v = ball ? row : inverse.map(along);
      const shift = along(center.map((q,j)=>sub(I(q),origin[j])));
      return add(shift,add(mul(I(radius),norm(v)),
        v.reduce((s,a,i)=>add(s,mul(core[i],I(Math.max(-a[0],a[1])))),I(0))))[1];
    };
    bounds.support = (j, side, k, m, sign, gate) => {
      const w = I(-m * sign),
        v = ball
          ? dims.map((i) => (i === j ? I(side) : i === k ? w : I(0)))
          : inverse.map((col) => add(mul(I(side), col[j]), mul(w, col[k])));
      const centered = add(mul(I(side), I(center[j])), mul(w, sub(I(center[k]), gate)));
      return add(
        centered,
        add(
          mul(I(radius), norm(v)),
          v.reduce((s, a, i) => add(s, mul(core[i], I(Math.max(-a[0], a[1])))), I(0)),
        ),
      )[1];
    };
    boxes.push(bounds);
  }
  return boxes;
}

export function clearAirVolume(room, emitter, aperture, k, sign, preparedBoxes) {
  const pane = room.rectangles[aperture],
    lamp = room.rectangles[emitter],
    air = room.media[0];
  const chart = sheetChart(pane),
    source = sheetChart(lamp);
  if (![chart.axisU, chart.axisV].every((v) => v.filter((x) => x.n).length === 1)) return;
  const gate = I(chart.center[k]),
    jset = dims.filter((j) => j !== k);
  const axial = (v) => mul(I(sign), sub(v, gate));
  const Q = rectangle(lamp),
    Qx = Q.map((s) => axial(s[k]));
  const bounds = extrema(rectangle(pane));
  const boxes = preparedBoxes ?? obstacleBoxes(room, emitter, aperture);
  if (!boxes) return;
  const flightBoxes = [
    ...boxes,
    ...[emitter, aperture].map((i) => {
      const b = extrema(rectangle(room.rectangles[i]));
      b.receiver = i;
      return b;
    }),
  ];
  const depth = Math.min(...jset.map((j) => (bounds[j][1] - bounds[j][0]) / 4), air.half[k] / 2);
  // An extended emitter parallel to the pane admits a full four-variable
  // ray domain in aperture position and solid angle.
  function rayFamily() {
    if (
      ![source.axisU, source.axisV].every((v) => v.filter((x) => x.n).length === 1 && !v[k].n) ||
      BigInt(sign) * crossQ(source.axisU, source.axisV)[k].n <= 0n
    )
      return;
    function insideEdges(c) {
      return dims.map((j) => {
        const h = addQ(absQ(c.axisU[j]), absQ(c.axisV[j]));
        return [I(subQ(c.center[j], h))[1], I(addQ(c.center[j], h))[0]];
      });
    }
    return angularAirMass({
      air,
      gate,
      k,
      sign,
      depth,
      axial,
      boxes,
      flightBoxes,
      opening: insideEdges(chart),
      source: insideEdges(source),
      sourceX: axial(I(source.center[k])),
      pane: pane.material,
    });
  }
  const plane = (j, side, m, h) => ({ j, side, m, h, scale: hypotOne(I(m))[1] });
  const line = (p, x) => add(I(p.h), mul(I(p.m), x));
  const gap = (p, x, y) => div(sub(mul(I(p.side), I(y)), line(p, x)), I(p.scale))[0];
  const desired = [];
  for (const j of jset)
    for (const side of [-1, 1]) {
      // The inward extent is exact from the axis-aligned physical chart.
      const half = addQ(absQ(chart.axisU[j]), absQ(chart.axisV[j]));
      const edge = I(side > 0 ? subQ(chart.center[j], half) : addQ(chart.center[j], half));
      const h = mul(I(side), edge)[1];
      const m = Math.max(...Q.map((s, i) => div(mul(I(side), sub(edge, s[j])), neg(Qx[i]))[1]));
      if (!Number.isFinite(m)) return;
      desired.push(plane(j, side, m, h));
    }
  const shadows = [];
  for (const box of boxes) {
    const x = axial(box[k]);
    if (x[1] < Math.min(...Qx.map((t) => t[0]))) continue;
    if (x[0] <= Math.max(...Qx.map((t) => t[1]))) return;
    const edges = [];
    for (const j of jset)
      for (const side of [-1, 1]) {
        const y = I(side > 0 ? box[j][1] : box[j][0]);
        // Every point e of the blocker satisfies oriented(e-q) <= m (ex-qx).
        const m = Math.max(...Q.map((s, i) => div(mul(I(side), sub(y, s[j])), sub(x, Qx[i]))[1]));
        const axisBound = sub(mul(I(side), y), mul(I(m), x))[1];
        const h = box.support ? Math.min(axisBound, box.support(j, side, k, m, sign, gate)) : axisBound;
        edges.push(plane(j, side, m, h));
        if (m < 0) edges.push(plane(j, side, 0, mul(I(side), y)[1]));
      }
    shadows.push({
      edges, depth: x[0], far: x[1],
      prepareMeasure: () => flightShadowMeasure(box, k, sign, gate, x, Q, Qx),
    });
  }
  const base = dims.map((j) => mid(bounds[j]));
  base[k] = mid(gate) + sign * depth;
  const x = axial(I(base[k]));
  for (const j of jset) {
    const limits = desired.filter((p) => p.j === j).map((p) => p.side * mid(line(p, x)));
    base[j] = (limits[0] + limits[1]) / 2;
  }
  const margin = (p) => {
    let r = x[0];
    for (const j of dims) {
      const distance = sub(I(air.half[j]), I(Math.max(...sub(I(p[j]), I(air.center[j])).map(Math.abs))))[0];
      r = Math.min(r, distance);
    }
    for (const e of desired) r = Math.min(r, gap(e, x, p[e.j]));
    for (const s of shadows) {
      if (r <= 0) break;
      let clearance = sub(I(s.depth), x)[0];
      for (const e of s.edges) clearance = Math.max(clearance, gap(e, x, p[e.j]));
      r = Math.min(r, clearance);
    }
    return r;
  };
  let center = base.slice(),
    radius = margin(center);
  // Consecutive obstacle edges delimit physical gaps. Any chosen centre is
  // tested against all the complete cones and the true medium boundary.
  for (const j of jset) {
    const edges = desired.concat(shadows.flatMap((s) => s.edges));
    const cuts = edges
      .filter((p) => p.j === j)
      .map((p) => p.side * mid(line(p, x)))
      .sort((a, b) => a - b);
    for (let i = 1; i < cuts.length; i++) {
      const p = base.slice();
      p[j] = (cuts[i - 1] + cuts[i]) / 2;
      const r = margin(p);
      if (r > radius) {
        radius = r;
        center = p;
      }
    }
  }
  if (!(radius > 0) || !Number.isFinite(radius)) {
    const angular = rayFamily();
    if (!angular) return;
    const { later, direct, matte, reflected, ...region } = angular;
    const {firstScatterDomain,...summary}=region;
    return { laterOver: later, directOver: direct, matte, reflected, firstScatterDomain, obstacles: boxes.length, region:summary };
  }
  // Prevent an equality on a tangent supporting plane becoming a blocked
  // pencil. The margin itself is already a directed lower enclosure.
  radius = mul(I(radius), I(1 - 2 ** -24))[0];
  const ballBox = center.map((v) => [sub(I(v), I(radius))[0], add(I(v), I(radius))[1]]);
  const area = crossQ(source.axisU, source.axisV).map(I);
  const sigma = air.scattering.map((s, i) => add(I(s), I(air.absorption[i])));
  const albedo = air.scattering.map((s, i) => (s ? div(I(s), sigma[i])[0] : 0));
  const diagonal = mul(I(2), norm(air.half.map(I)))[1];
  function sourceFloor(box, beforeAir = false) {
    const projected = area.reduce((s, a, j) => add(s, mul(a, sub(box[j], I(source.center[j])))), I(0));
    if (!(projected[0] > 0)) return;
    const upperLength = Math.max(
      ...Q.map((s) => norm(dims.map((j) => I(Math.max(...sub(box[j], s[j]).map(Math.abs)))))[1]),
    );
    const sourceSolidAngle = div(
      mul(I(4), I(projected[0])),
      mul(I(upperLength), mul(I(upperLength), I(upperLength))),
    )[0];
    const axialGap = Math.min(...Q.map((s) => mul(I(sign), sub(box[k], s[k]))[0]));
    const cosine = Math.min(1, div(I(axialGap), I(upperLength))[0]);
    if (!(cosine > 0)) return;
    const n = I(pane.material.ior),
      ci = I(cosine);
    const refracted = sqrt(add(sub(mul(n, n), I(1)), mul(ci, ci)));
    const transmission = div(mul(I(2), mul(ci, refracted)), add(mul(ci, ci), mul(refracted, refracted)))[0];
    return albedo.map((c, i) => {
      if (!(c > 0)) return 0;
      const peak = mul(
        div(I(sourceSolidAngle), mul(I(4), pi)),
        mul(I(transmission), I(pane.material.transmittance[i])),
      );
      return Math.max(0, mul(mul(I(c), peak), beforeAir ? I(1) : I(beerEnclosure(mul(sigma[i], I(diagonal))[1])[0]))[0]);
    });
  }
  // Every point in the physical common beam sees the whole emitter.
  // The axial distance traveled inside air bounds its incident Beer path
  // at any point along a subsequent receiving chord.
  const airBox=air.center.map((x,j)=>[sub(I(x),I(air.half[j]))[0],add(I(x),I(air.half[j]))[1]]);
  const airInner=air.center.map((x,j)=>[sub(I(x),I(air.half[j]))[1],add(I(x),I(air.half[j]))[0]]);
  const airRange=axial(airBox[k]);
  const gapToSource=Math.min(...Q.map(y=>mul(I(sign),sub(airBox[k],y[k]))[0]));
  const farToSource=Math.max(...Q.map(y=>norm(airBox.map((v,j)=>I(Math.max(...sub(v,y[j]).map(Math.abs)))))[1]));
  const fullFloor=sourceFloor(airBox,true);
  const fullBeam=gapToSource>0&&fullFloor?{k,sign,gate,airInner,airRange,desired,shadows,
    metric:div(I(farToSource),I(gapToSource))[1],floor:fullFloor}:undefined;
  const floor = sourceFloor(ballBox);
  if (!floor) return;
  const inner = albedo.map((c, i) => {
    if (!(c > 0)) return 0;
    const d = I(floor[i]);
    const tau = mul(I(2 * radius), sigma[i]),
      removed = sub(I(1), I(beerEnclosure(tau[1])[0]));
    const retention = Math.max(0, mul(I(0.5), sub(I(1), div(removed, tau)))[0]);
    return Math.max(0, div(d, sub(I(1), mul(I(c), I(retention))))[0]);
  });
  const volume = div(mul(mul(I(4), pi), mul(I(radius), mul(I(radius), I(radius)))), I(3));
  const rho = mul(I(radius), I(radius));
  function ballLater(ends) {
    // A common separating coordinate certifies every chord from this
    // receiver set to every point of the emitting volume.
    for (const p of ends)
      for (const j of dims)
        if (sub(I(air.half[j]), I(Math.max(...sub(I(p[j]), I(air.center[j])).map(Math.abs))))[0] < 0)
          return [0, 0, 0];
    if (
      flightBoxes.some(
        (box) =>
          !dims.some(
            (j) =>
              Math.max(ballBox[j][1], ...ends.map((p) => p[j])) < box[j][0] ||
              Math.min(ballBox[j][0], ...ends.map((p) => p[j])) > box[j][1],
          ),
      )
    )
      return [0, 0, 0];
    return ballKernel(ends);
  }
  function ballKernel(ends) {
    const farSquared = Math.max(
      ...ends.map(
        (p) =>
          dims.reduce((s, j) => {
            const dx = sub(I(p[j]), I(center[j]));
            return add(s, mul(dx, dx));
          }, I(0))[1],
      ),
    );
    // Uniform points in a ball have E|p-Y|²=|p-centre|²+3r²/5.
    // Jensen gives a positive integral for the entire ball-to-point transfer.
    const mean = add(I(farSquared), div(mul(I(3), rho), I(5))),
      h = sqrt(mean)[1];
    return inner.map((v, i) =>
      v
        ? Math.max(
            0,
            mul(
              I(v),
              mul(
                I(air.scattering[i]),
                mul(div(volume, mul(mul(I(4), pi), mean)), I(beerEnclosure(mul(sigma[i], I(h))[1])[0])),
              ),
            )[0],
          )
        : 0,
    );
  }
  const slopes = dims.map(
    (j) => (base[j] - mid(I(source.center[j]))) / (sign * (base[k] - mid(I(source.center[k])))),
  );
  if(fullBeam)fullBeam.slopes=slopes.map(I);
  const region = illuminatedAirMass({
    air,
    gate,
    k,
    sign,
    depth,
    axial,
    boxes,
    flightBoxes,
    shadows,
    desired,
    slopes,
    sourceFloor,
  });
  function laterOver(ends) {
    const local = ballLater(ends);
    const wide = region?.later(ends);
    return wide ? local.map((v, i) => Math.max(v, wide[i])) : local;
  }
  return {
    center,
    radius,
    firstBall: { box: ballBox, response:emittingAirBall(center,radius,air), power: floor.map((v,i)=> Math.max(0,mul(mul(mul(I(4),pi),sigma[i]),mul(volume,I(v)))[0])) },
    inner,
    laterOver,
    matte: region?.matte,
    firstScatterDomain:region?.firstScatterDomain,
    fullBeam,
    reflected(ends, reach, rim) {
      const fromBall = reach(ballBox, flightBoxes) ? ballKernel(ends) : [0, 0, 0];
      const fromRegion = region?.reflected(ends, reach, rim);
      return fromRegion ? fromBall.map((v, i) => Math.max(v, fromRegion[i])) : fromBall;
    },
    directOver(ends) {
      const regional = region?.direct(ends) ?? [0, 0, 0];
      const r2 = mul(I(radius), I(radius))[0];
      const inside = ends.every(
        (p) =>
          dims.reduce((s, j) => {
            const v = sub(I(p[j]), I(center[j]));
            return add(s, mul(v, v));
          }, I(0))[1] < r2,
      );
      return inside ? regional.map((v, i) => Math.max(v, floor[i])) : regional;
    },
    obstacles: boxes.length,
    region: region && {
      measure: region.measure,
      area: region.area,
      mass: region.mass,
      depth: region.depth,
      masks: region.masks,
    },
  };
}
