// Scene-space relations shared by primary and onward consumers of a packed
// homogeneous ball. An exclusion applies to one donor or relay, never to the
// air carried by the same line or to light arriving via another interface.
import { prepareSphereDonorSupport } from './sphere-donor-support.js';
import { sphereRelayApertures } from './sphere-relay-aperture.js';

function rectangle(s) {
  if (s.r || s.kind !== 0 || s.v.length !== 4) return;
  const axis = s.n.findIndex((n, k) => Math.abs(n) === 1 && s.n.every((x, i) => i === k || x === 0));
  if (axis < 0 || s.v.some((p) => p[axis] !== s.c[axis])) return;
  const spans = s.c.map((_, k) => [Math.min(...s.v.map((p) => p[k])), Math.max(...s.v.map((p) => p[k]))]);
  if (new Set(s.v.map((p) => p.join(','))).size !== 4) return;
  // Require the actual inward half spaces used by the packet hit predicate.
  const inner = s.v.map((p) => [...p]);
  for (const [j, p] of s.v.entries()) {
    const e = s.sides[j],
      k = e.findIndex((x) => Math.abs(x) === 1);
    if (
      k < 0 ||
      k === axis ||
      !e.every((x, i) => i === k || x === 0) ||
      !spans[k].includes(p[k]) ||
      p[k] !== s.v[(j + 1) % 4][k] ||
      e[k] > 0 !== (p[k] === spans[k][0])
    )
      return;
    if (!(spans[k][1] - spans[k][0] > 8e-6)) return;
    inner[j][k] += e[k] * 4e-6;
    inner[(j + 1) % 4][k] += e[k] * 4e-6;
  }
  const domain = spans.map(([l, h], i) => (i === axis ? [l, h] : [l - 4e-6, h + 4e-6]));
  return { axis, domain, blocker: { vertices: inner, m: { kind: 'diffuse' } } };
}

export function sphereRoomApertures(ball, shapes, authored) {
  const relays = sphereRelayApertures(ball, shapes, authored),
    donors = new Map();
  const rectangles = new Map();
  for (const s of shapes) {
    const face = rectangle(s);
    if (face) rectangles.set(s.i, face);
  }
  // Eligibility changes only when a donor lies past a physical gate plane.
  const byAxis = Array.from({ length: 3 }, () => [[], []]);
  for (const f of rectangles.values()) {
    const h = f.domain[f.axis][0];
    if (h !== ball.c[f.axis]) byAxis[f.axis][Number(h > ball.c[f.axis])].push({ h, blocker: f.blocker });
  }
  for (const sides of byAxis)
    for (const [side, gates] of sides.entries()) gates.sort((a, b) => (side ? a.h - b.h : b.h - a.h));
  const physical = { center: ball.c, radius: ball.r };
  const work = {
    planarDonors: rectangles.size,
    donorConstructions: 0,
    donorHeightTests: 0,
    donorFaceTests: 0,
    donorEdgeProofs: 0,
    donorRoots: 0,
    donorBoxBytes: 0,
    relay: relays.work,
  };
  function donor(id) {
    const face = rectangles.get(id);
    if (!face) return;
    if (!donors.has(id)) {
      const blockers = [];
      const above = face.domain[face.axis][0] > ball.c[face.axis];
      for (const gate of byAxis[face.axis][Number(above)]) {
        work.donorHeightTests++;
        if (above ? gate.h >= face.domain[face.axis][0] : gate.h <= face.domain[face.axis][0]) break;
        blockers.push(gate.blocker);
      }
      const support = prepareSphereDonorSupport(physical, face.domain, face.axis, blockers);
      donors.set(id, support);
      work.donorConstructions++;
      work.donorFaceTests += support.stats.inspectedFaces;
      work.donorEdgeProofs += support.stats.edgeProofs;
      work.donorRoots += support.stats.roots;
      work.donorBoxBytes += support.stats.numericBoxBytes;
    }
    return donors.get(id);
  }
  const authoredDonors = new Map();
  function excludesDonorFamily(id, axis, sine, counters) {
    const packed = donor(id);
    if (!packed?.stats.gateAccepted || !packed.excludesFamily(axis, sine, counters)) return false;
    if (!authored) return true;
    // A sub-float32 gap or changed sheet endpoint can alter a physical
    // shadow. Require the independently prepared authored domain as well.
    if (!authoredDonors.has(id)) authoredDonors.set(id, authored.donor(ball.i, id));
    counters.authoredDonorChecks = (counters.authoredDonorChecks ?? 0) + 1;
    return authoredDonors.get(id)?.excludesFamily(axis, sine, counters) === true;
  }
  return { work, donor, excludesDonorFamily, excludes: relays.excludes };
}
