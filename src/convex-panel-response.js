// Direct two-sided finite-moment feedback. Only the smaller side needs an
// elimination. A unit source per channel serves every later intensity edit.
import { equilibriumSolve } from './light-work.js';
import { factorSystem } from './linear-system.js';
import { partitionConvexPanels } from './convex-panel-geometry.js';
import { panelCharts, boxDistance } from './panel-moments.js';
import { panelCertificate } from './panel-residual.js';
import { sourceGroups, panelRange, compilePanelReads } from './panel-observation.js';
import { directSheetDisplay } from './parallel-feedback.js';
import * as iv from './elementary-interval.js';

function materialResponse(geometry, pose) {
  const { groups, nodes, K, pieces } = geometry,
    [body, panels] = nodes;
  const values = nodes.map((side) =>
    side.map((n) => {
      const d = pose.lightPosition.map((x, k) => x - n.p[k]),
        p = n.chart;
      const unit = p.lit ? Math.max(0, d[p.axis] * p.sign) / Math.hypot(...d) ** 3 : 0;
      return pose.shapes[p.owner].color.map((c) => c * unit);
    }),
  );
  if (!geometry.gram) {
    const owners = [...new Set(panels.map((p) => p.chart.owner))];
    geometry.gram = owners.map((owner) => {
      const indices = panels.flatMap((p, k) => (p.chart.owner === owner ? [k] : []));
      const weighted = K.map((row) => Float64Array.from(indices, (k) => row[k] * panels[k].w));
      const raw = K.map((row) => Float64Array.from(indices, (k) => row[k]));
      const gram = body.map(() => new Float64Array(body.length));
      for (let i = 0; i < body.length; i++)
        for (let j = 0; j <= i; j++) {
          const a = weighted[i],
            b = raw[j];
          let v = 0;
          for (let k = 0; k < a.length; k++) v += a[k] * b[k];
          gram[i][j] = gram[j][i] = v;
        }
      return { owner, gram };
    });
  }
  equilibriumSolve();
  for (let c = 0; c < 3; c++) {
    const rho = (n) => pose.shapes[n.chart.owner].color[c];
    const rows = body.map((a, i) => {
      const row = new Float64Array(body.length);
      row[i] = 1;
      for (const { owner, gram } of geometry.gram) {
        const gain = rho(a) * pose.shapes[owner].color[c],
          g = gram[i];
        for (let j = 0; j < body.length; j++) row[j] -= gain * body[j].w * g[j];
      }
      return row;
    });
    const rhs = body.map(
      (n, i) => values[0][i][c] + rho(n) * panels.reduce((v, p, k) => v + K[i][k] * p.w * values[1][k][c], 0),
    );
    const x = factorSystem(rows)(rhs);
    for (let i = 0; i < body.length; i++) values[0][i][c] = x[i];
    for (const [k, p] of panels.entries())
      values[1][k][c] += rho(p) * body.reduce((s, b, i) => s + K[i][k] * b.w * x[i], 0);
  }
  for (const [j, side] of groups.entries()) {
    let i = 0;
    for (const p of side)
      for (const n of p.nodes) {
        const rgb = values[j][i++];
        if (rgb.some((v) => !(v >= 0 && Number.isFinite(v)))) return null;
        n.coeff = rgb;
      }
  }
  const programs = [],
    seamPrograms = [];
  const faces = [...new Map(pieces.filter((p) => p.body).map((p) => [p.owner, p])).values()];
  const seam = faces.map((p) => ({ axis: p.axis, sign: p.sign, offset: p.offset, plane: p.planeValue }));
  geometry.seams = [];
  for (const p of groups[1]) p.seamLinks = [];
  for (const p of pieces) {
    const c = pose.shapes[p.owner].color;
    if (!programs[p.owner]) programs[p.owner] = sourceGroups(p, groups[p.body ? 1 : 0], c);
    if (!p.body) continue;
    const inward = { ...p, sign: -p.sign, seam };
    if (!seamPrograms[p.owner]) seamPrograms[p.owner] = sourceGroups(inward, groups[1], c);
    geometry.seams.push(inward);
    for (const b of groups[1]) {
      const delta = (axis, l, h, offset) =>
        Math.max(...iv.add([l[axis], h[axis]], [-offset[1], -offset[0]]).map(Math.abs));
      if (!b.poly.some((v) => BigInt(inward.sign) * (v[p.axis] * p.offset.d - v[3] * p.offset.n) > 0n))
        continue;
      if (
        !seam.some(
          (g) =>
            g.axis !== p.axis &&
            b.poly.some((v) => BigInt(g.sign) * (v[g.axis] * g.offset.d - v[3] * g.offset.n) > 0n),
        )
      )
        continue;
      const gap = boxDistance(b, p);
      if (!(gap > 0)) return null;
      b.seamLinks.push({
        b: inward,
        gap,
        height: delta(b.axis, p.lo, p.hi, b.planeValue),
        opposite: delta(p.axis, b.lo, b.hi, p.planeValue),
      });
    }
  }
  const proof = panelCertificate(geometry, pose, programs);
  return proof && { programs, seamPrograms, proof };
}
const geometryKey = (pose, incidence) =>
  JSON.stringify([
    pose.lightPosition,
    incidence.map((g) => [g.sheet.support, ...g.vertices].map((v) => v.join(','))),
  ]);
export function sameConvexMaterials(pose, incidence, cache) {
  return (
    cache?.convexPanels?.response &&
    incidence.every((g) => g.sheet) &&
    pose.shapes.every((s) => !s.emission?.length) &&
    cache.convexPanels.material === JSON.stringify(pose.shapes.map((s) => s.color)) &&
    cache.convexPanels.key === geometryKey(pose, incidence)
  );
}
export function convexPanelRelationship(pose, incidence, emission, budget, cache, topology) {
  if (
    !budget ||
    incidence.some((g) => !g.sheet) ||
    pose.shapes.some((s) => s.emission?.length || s.color.some((c) => c >= 1))
  )
    return null;
  // Exact support and ordered vertices are the geometry key, including the
  // lamp position because illumination boundaries define donor charts.
  const key = geometryKey(pose, incidence);
  const material = JSON.stringify(pose.shapes.map((s) => s.color));
  const degree = Math.max(3, Math.ceil(-Math.log(budget) / 1.3));
  let entry = cache?.convexPanels;
  if (entry?.key !== key || entry.degree !== degree) {
    const partition = partitionConvexPanels(pose, incidence, topology);
    if (!partition) return null;
    const geom = panelCharts(partition, incidence, degree);
    if (!geom) return null;
    entry = { key, degree, partition, geom };
    if (cache) cache.convexPanels = entry;
  }
  if (entry.material !== material) {
    const response = materialResponse(entry.geom, pose);
    if (!response) return null;
    Object.assign(entry, { material, response });
  }
  const { partition, geom, response } = entry,
    { programs, seamPrograms, proof } = response;
  const scale = (a) => a.map((rgb) => rgb.map((v, k) => iv.mul([0, v], [0, pose.lampRGB[k]])[1]));
  const settledErrorRGB = scale(proof.settledErrorRGB);
  if (settledErrorRGB.flat().some((v) => !(v <= budget))) return null;
  const base = directSheetDisplay(
    pose,
    incidence,
    emission,
    pose.shapes.map(() => [{ supplied: true }, { supplied: true }]),
  );
  const buildReads = !response.reads;
  const sides = base.map((traces, i) =>
    traces.map((t, s) => {
      const groups = s === partition.relation.side.get(i) ? programs[i] : seamPrograms[i];
      if (!groups?.length) return t;
      const pieces = geom.pieces.filter((p) => p.owner === i);
      const box = [0, 1, 2].map((k) => [
        Math.min(...pieces.map((p) => p.lo[k])),
        Math.max(...pieces.map((p) => p.hi[k])),
      ]);
      if (buildReads && s === partition.relation.side.get(i))
        compilePanelReads(groups, box, pieces[0].axis, budget, pose.lampRGB);
      const indirect = panelRange(groups, box, pose.lampRGB);
      if (!indirect) return null;
      return { ...t, panelGroups: groups, planeDirect: { ...t.planeDirect, indirect, power: pose.lampRGB } };
    }),
  );
  response.reads = true;
  if (sides.flat().some((t) => !t)) return null;
  return {
    sides,
    feedbackAccounted: true,
    certificate: {
      method: 'convex body and finite panel moments',
      absoluteBudget: budget,
      residualRGB: scale(proof.residualRGB),
      settledErrorRGB,
      degree,
      moments: geom.nodes.map((g) => g.length),
      materialSystemSize: geom.nodes[0].length,
      directedRelationships: geom.pieces.reduce((s, p) => s + p.links.length, 0),
    },
  };
}
