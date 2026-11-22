// Physical finite-area domain for a supplied point-lamp reflection. The two
// finite sight constraints act on the same source. An undecided curved cut
// withholds the whole area value for the pair.
import { dot, plane, cross, point } from '../../src/projective-geometry.js';
import { planeExtrema } from '../../src/shape-support.js';
import { bindIncidence, obstructed } from '../../src/optical-incidence.js';
import { cut, removeShadow } from './lamp-solid-angle.js';
const world = (p) => p.slice(0, 3).map((n) => ({ n, d: p[3] }));
const sub = (a, b) => a.slice(0, 3).map((x, k) => x * b[3] - b[k] * a[3]);
function hasArea(poly) {
  if (poly.length < 3) return false;
  const a = poly[0],
    b = poly.find((p) => sub(p, a).some(Boolean));
  return b && poly.some((p) => cross(sub(b, a), sub(p, a)).some(Boolean));
}
function trim(poly, l) {
  const h = poly.map((p) => dot(l, p));
  if (h.every((x) => x <= 0n)) return [];
  return h.every((x) => x >= 0n) ? poly : cut(poly, h)[0];
}
function removeSheets(poly, domain, i, skip) {
  let pieces = [poly];
  for (const g of domain.groups)
    if (g.sheet && g.owner !== i && g.owner !== skip && !g.bound.onPlane)
      pieces = pieces.flatMap((p) => removeShadow(p, [g.bound.behind, ...g.bound.sides]));
  return pieces.filter(hasArea);
}
export function nativeCut(g, eye, poly, base) {
  const vertices = [eye, ...poly],
    r = g.solid.radius;
  for (const [k, l] of g.solid.rows.entries())
    for (const sign of [-1n, 1n]) {
      if (
        vertices.every((p) => sign * dot(l, p) >= (r + g.solid.core[k]) * p[3]) &&
        vertices.some((p) => sign * dot(l, p) > (r + g.solid.core[k]) * p[3])
      )
        return 'clear';
    }
  const toward = dot(base, eye) < 0n ? base.map((x) => -x) : base;
  if (planeExtrema(g.support, toward)[1] <= 0) return 'clear';
  for (const [k, p] of poly.entries()) {
    const z = plane(cross(sub(p, eye), sub(poly[(k + 1) % poly.length], eye)), eye);
    const direction = poly.map((v) => dot(z, v)).find((x) => x);
    if (direction && planeExtrema(g.support, direction < 0n ? z.map((x) => -x) : z)[1] <= 0) return 'clear';
  }
  return poly.every((p) => obstructed({ groups: [g] }, world(p), -1)) ? 'blocked' : 'unresolved';
}
export function lampAreaDomains(geometry, lamp) {
  const E = lamp && point(lamp),
    direct = lamp && bindIncidence(geometry, lamp);
  const sources = geometry.map((g, i) =>
    !g.sheet
      ? []
      : !E
        ? [g.vertices]
        : dot(g.sheet.support, E)
          ? removeSheets(g.vertices, direct, i, -1)
          : [],
  );
  return function atReceiver(p, n, owner) {
    const P = point(p),
      horizon = plane(point(n).slice(0, 3), P),
      seen = bindIncidence(geometry, p);
    return geometry.map((g, i) => {
      if (i === owner) return { status: 'zero' };
      if (!g.sheet)
        return { status: planeExtrema(g.support, horizon)[1] <= 0 ? 'zero' : 'missing curved source' };
      const support = g.sheet.support;
      if (!dot(support, P) || (E && dot(support, E) * dot(support, P) <= 0n)) return { status: 'zero' };
      const aperture = sources[i]
        .map((poly) => trim(poly, horizon))
        .filter(hasArea)
        .flatMap((poly) => removeSheets(poly, seen, i, owner));
      const cells = [],
        curvedCells = [];
      for (const poly of aperture) {
        let state = 'clear';
        const cuts = [];
        for (const [domain, eye] of [
          [direct, E],
          [seen, P],
        ]) {
          if (!domain) continue;
          for (const b of domain.groups) {
            if (!b.solid || (domain === seen && b.owner === owner)) continue;
            const c = nativeCut(b, eye, poly, support);
            if (c === 'blocked') {
              state = c;
              break;
            }
            if (c === 'unresolved') {
              state = c;
              cuts.push({ owner: b.owner, eye });
            }
          }
          if (state === 'blocked') break;
        }
        if (state === 'clear') cells.push(poly);
        if (state === 'unresolved') curvedCells.push({ poly, cuts });
      }
      return {
        status: curvedCells.length ? 'missing curved aperture' : cells.length ? 'clear' : 'zero',
        pending: curvedCells.length,
        curvedCells,
        cells,
      };
    });
  };
}
