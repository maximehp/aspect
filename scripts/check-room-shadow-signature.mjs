// A source-specific exact diagnostic of the recovered paper function with
// every other studio surface left in the equilibrium. Research only.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { buildRoom } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { sheetChart } from '../src/sheet-geometry.js';
import { exact, addQ, subQ, mulQ, divQ, dotQ, roundedNumber, absQ } from '../src/authored-scalar.js';
import { point, dot, cross } from '../src/projective-geometry.js';
import { boundSheet, compileIncidence, materialSide } from '../src/optical-incidence.js';
import { horizonProducts } from '../research/lighting/horizon-products.js';
import { firstBlocker } from './reference-segment.mjs';
import { sceneHash, studioStudies } from './studio-response-file.mjs';
const q = (n) => ({ n, d: 1n }),
  plus = (a, b) => a.map((v, i) => addQ(v, b[i])),
  minus = (a, b) => a.map((v, i) => subQ(v, b[i]));
const times = (v, z) => v.map((x) => mulQ(x, z)),
  sq = (x) => mulQ(x, x);
const normal = (l) => l.slice(0, 3).map(q),
  at = (row, x) => addQ(dotQ(normal(row), x), q(row[3]));
function onto(x, row) {
  const n = normal(row);
  return minus(x, times(n, divQ(at(row, x), dotQ(n, n))));
}
const distance2 = (p, l) => divQ(sq(at(l, p)), dotQ(normal(l), normal(l)));
const ratio = (x) => x.n + '/' + x.d;
function shadowEdges(pose, geo, i, j) {
  const P = geo[i],
    W = geo[j],
    chart = sheetChart(pose.shapes[i]);
  if (cross(P.sheet.support, W.sheet.support).some(Boolean)) throw Error('requires parallel regular sheets');
  const trace = horizonProducts(pose, geo, i).find((t) =>
    t.rows.some((r) => r.source === pose.shapes[j].id && r.status === 'fixed physical aperture'),
  );
  assert(
    trace &&
      !trace.reachesExterior &&
      trace.rows.every((r) => r.status === 'zero' || r.status === 'fixed physical aperture'),
  );
  const sources = trace.rows.filter((r) => r.status === 'fixed physical aperture');
  const wall = sources.find((r) => r.source === pose.shapes[j].id);
  assert.deepEqual(
    new Set(wall.vertices.map((p) => p.join('/'))),
    new Set(W.vertices.map((p) => p.join('/'))),
  );
  const eye = pose.lightPosition.map(exact),
    shadow = boundSheet(P.sheet, point(eye)),
    h2 = distance2(chart.center, W.sheet.support);
  const cw = onto(chart.center, W.sheet.support),
    N = normal(W.sheet.support),
    eyeHeight = at(W.sheet.support, eye);
  assert((wall.side === 1 ? 1n : -1n) * eyeHeight.n > 0n && trace.lamp === 'zero' && !trace.emission.length);
  const shadows=geo.flatMap(g=>g.sheet && g!==W ? [{owner:g.owner,form:boundSheet(g.sheet,point(eye))}]:[]).filter(s=>!s.form.onPlane);
  const cuts=[...P.sheet.sides,...W.sheet.sides,...shadows.flatMap(s=>[s.form.behind,...s.form.sides])];
  function witness(owner, form, edge, y, m) {
    const p=onto(y,P.sheet.support);

    if (
      P.sheet.sides.some((l) => at(l, p).n <= 0n) ||
      W.sheet.sides.some((l) => at(l, y).n <= 0n) ||
      at(form.behind, y).n <= 0n ||
      form.sides.some((l, k) => k !== edge && at(l, y).n <= 0n)
    )
      return null;
    const other=firstBlocker(geo,eye,y,owner,j);
    if(other>=0) return {owner:pose.shapes[owner].id,edge,blockedBy:pose.shapes[other].id};
    assert(geo.every((g) => g.owner === j || materialSide(g, y) > 0));
    const step = divQ(
        exact(-1),
        m.map(absQ).reduce((a, b) => (subQ(a, b).n > 0n ? a : b)),
      ),
      outward = times(m, step);
    const test = times(outward, exact(2 ** -70));
    assert.equal(firstBlocker(geo, eye, plus(y, test), -1, j), -1);
    assert.equal(firstBlocker(geo, eye, minus(y, test), -1, j), owner);
    // The other fixed support planes lie farther away than the singular wall.
    const others = sources
      .filter((r) => r !== wall)
      .map((r) => {
        const other = geo[pose.shapes.findIndex((s) => s.id === r.source)],
          d = distance2(p, other.sheet.support);
        assert(subQ(d, h2).n > 0n);
        return Math.sqrt(roundedNumber(d));
      });
    const ray = minus(eye, y),
      r2 = dotQ(ray, ray);
    const cosineOverR2Squared = divQ(distance2(eye, W.sheet.support), mulQ(sq(r2), r2));
    const jumps = pose.lampRGB.map((v, k) =>
      mulQ(sq(mulQ(exact(v), exact(pose.shapes[j].color[k]))), cosineOverR2Squared),
    );
    const coefficients = jumps.map((v, k) =>
      divQ(mulQ(mulQ(v, h2), sq(exact(pose.shapes[i].color[k]))), exact(4)),
    );
    return {
      owner:pose.shapes[owner].id,
      edge,
      wallPosition: y.map(roundedNumber),
      receiver: p.map(roundedNumber),
      outward: outward.map(roundedNumber),
      distanceToOtherSourcePlanes: Math.min(...others),
      gap: Math.sqrt(roundedNumber(h2)),
      wallJump: jumps.map((x) => Math.sqrt(roundedNumber(x))),
      imaginaryCoefficient: coefficients.map((x) => Math.sqrt(roundedNumber(x))),
      coefficientSquared: coefficients.map(ratio),
    };
  }
  function edgeFrame(row) {
    const n=normal(row),m=minus(n,times(N,divQ(dotQ(n,N),dotQ(N,N))));
    if(!dotQ(m,m).n) return null;
    return {m,origin:minus(cw,times(m,divQ(at(row,cw),dotQ(m,m)))),axis:cross(row,W.sheet.support).map(q)};
  }
  const results=shadow.sides.flatMap((row,edge)=>{
    const f=edgeFrame(row);return f?[witness(i,shadow,edge,f.origin,f.m)].filter(Boolean):[];
  });
  const directions=[],independentEdges=[];
  for(const {owner,form} of shadows) for(const [edge,row] of form.sides.entries()) {
    const f=edgeFrame(row);
    if(!f) continue;
    const n=point(f.m).slice(0,3);
    if(directions.some(v=>cross(v,n).every(x=>!x))) continue;
    const crossings=cuts.flatMap(l=>{
      const slope=dotQ(normal(l),f.axis);
      return slope.n?[divQ(at(l,f.origin),mulQ(exact(-1),slope))]:[];
    }).sort((a,b)=>Math.sign(Number(subQ(a,b).n)));
    // Intersections with all planar shadows and footprint sides give
    // exact candidates. A successful strict native segment certificate is
    // sufficient; an unsuccessful candidate makes no negative assertion.
    const intervals=[exact(0)];
    crossings.slice(1).forEach((t,k)=>{if(subQ(t,crossings[k]).n>0n)intervals.push(mulQ(exact(.5),addQ(t,crossings[k])));});
    for(const t of intervals) {
      const w=witness(owner,form,edge,plus(f.origin,times(f.axis,t)),f.m);
      if(!w?.wallPosition) continue;
      independentEdges.push({...w,integerNormal:n.map(String)});directions.push(n);break;
    }
    if(directions.some((v,k)=>directions.slice(0,k).some(w=>dot(v,w)!==0n))) break;
  }
  const excludesEveryOrthonormalFrame=directions.some((v,k)=>directions.slice(0,k).some(w=>dot(v,w)!==0n && cross(v,w).some(Boolean)));
  return { sourceApertures: sources.length, results,independentEdges,excludesEveryOrthonormalFrame };

}
const output = studioStudies.map(([name, edits]) => {
  const room = buildRoom(edits),
    pose = sceneGeometry(room),
    g = compileIncidence(pose.shapes);
  const i = pose.shapes.findIndex((s) => s.id === 'print-paper'),
    j = pose.shapes.findIndex((s) => s.id === 'north-wall');
  if (!pose.lampRGB.some(Boolean)) return { name, sceneHash: sceneHash(room), pointLamp: false };
  const report = shadowEdges(pose, g, i, j);
  if (name === 'studio') {
    const witness = report.results.find((r) => r.wallPosition);
    assert(witness);
    const wall = pose.shapes[j],
      p = witness.wallPosition;
    const readings = [1, -1].map((sign) => {
      const x = p.map((v, k) => v + sign * 2 ** -21 * witness.outward[k]);
      const pointUV = [wall.axisU, wall.axisV].map(
        (v) =>
          (1 + v.reduce((z, a, k) => z + a * (x[k] - wall.center[k]), 0) / v.reduce((z, a) => z + a * a, 0)) /
          2,
      );
      const run = JSON.parse(
        execFileSync(process.execPath, [
          'scripts/probe-light.mjs',
          wall.id,
          '0',
          '0',
          'front',
          '24',
          '32768',
          JSON.stringify(edits),
          JSON.stringify({ pointUV }),
        ]),
      );
      return { pointUV, indirect: run.reference, standardError: run.standardError, paths: run.paths };
    });
    assert(
      readings[0].indirect.every(
        (v, k) =>
          Math.abs(v - readings[1].indirect[k]) <=
          5 * (readings[0].standardError[k] + readings[1].standardError[k]),
      ),
    );
    report.independentWall = readings;
  }
  return { name, sceneHash: sceneHash(room), ...report };
});
console.log(JSON.stringify(output, null, 2));
