// A first lit matte donates directly to a second matte, followed by
// one or more gas scatters before the next material. Keep one clear
// product per ordered pair. Different pairs are disjoint histories.
import { volumeExitStop } from './volume-exit-stop.js';
import { openAir } from './air-intersection.js';
import { landingAirAngle, clearLanding } from './landing-air-angle.js';
import { interval as I, add } from '../elementary-interval.js';
const axes = [0, 1, 2];
const clip = (a, b) => [Math.max(a[0], b[0]), Math.min(a[1], b[1])];
export function installLandingAir(sides, ids, medium, insideAir, obstacles, airVolumes, owner, slots) {
  const begin = performance.now();
  const work = {
    extra: 0,
    exitTests: 0,
    cycles: 0,
    maxRate: 0,
    launchMs: 0,
    angleMs: 0,
    attachMs: 0,
    launches: 0,
    outside: 0,
    blocked: 0,
    pairs: 0,
    hullTrials: 0,
    prepared: 0,
    reused: 0,
    moments: 0,
    products: 0,
    attempts: 0,
    attached: 0,
  };
  for (const s of sides)
    for (const { t } of s.lamps) {
      t.landingAir = new Map();
      t.gasReturns = [];
    }
  if (!medium.scattering.some(Boolean)) return work;
  for (const s of sides)
    for (const [i, { t }] of s.lamps.entries()) {
      const d = t.d,
        k = d?.axis;
      if (s.law || !s.within || k === undefined || !t.sheetDonors?.some((q) => q.op.profile?.landing))
        continue;
      const hulls = airVolumes.get(d) ?? openAir(d, insideAir, obstacles, owner, work);
      const size = (h) =>
        h.face.reduce((v, [l, r], j) => v * (j === k ? h.air[k][1] - h.air[k][0] : r - l), 1);
      const ordered = hulls.volumes.slice().sort((a, b) => size(b) - size(a));
      for (const { id, side, op } of t.sheetDonors) {
        const pair = id + ',' + side;
        if (!op.profile?.landing || t.landingAir.has(pair)) continue;
        work.pairs++;
        const key = ['auto', s.id, s.side, id, side, ids[i]].join(','),
          slot = slots.get(key) ?? {};
        for (const h of ordered) {
          work.hullTrials++;
          const face = h.face.map((q, j) => (j === k ? d.box[k] : q));
          // The landing exists only on the emitting side of its
          // donor. Prove the clear flight on that same support before
          // constructing any longitudinal light or shadow moments.
          const { a, plane, donorSign } = op.geometry;
          const box = face.map((q) => q.slice());
          if (donorSign > 0) box[a][0] = Math.max(box[a][0], plane[1]);
          else box[a][1] = Math.min(box[a][1], plane[0]);
          const gas = box.map((q, j) => (j === k ? h.air[k] : q));
          if (!clearLanding(box, d, gas, medium, obstacles, work, insideAir)) continue;
          const start = performance.now();
          const law = op.profile.landing(face, {});
          work.launchMs += performance.now() - start;
          if (!law) continue;
          work.launches++;
          const at = performance.now();
          const field = landingAirAngle(law, d, gas, medium, obstacles, slot, s.color);
          work.angleMs += performance.now() - at;
          if (!field?.joint) continue;
          slots.set(key, slot);
          work.prepared++;
          if (field.rate.some(Boolean)) work.cycles++;
          work.maxRate = Math.max(work.maxRate, ...field.rate);
          work.reused += Number(field.joint.work.reused);
          work.moments += field.joint.work.moments;
          work.products += field.joint.work.products;
          t.landingAir.set(pair, field);
          const attach = performance.now();
          for (const target of sides) {
            const next = target.lamps[i].t,
              b = next.d,
              j = b?.axis;
            if (!target.within || target.law || j === undefined) continue;
            work.attempts++;
            const whole = b.innerBox.map((q, l) => (j === l ? b.box[j] : q));
            const part = whole.map((q, l) => (j === l ? q : clip(q, gas[l])));
            let sent =
              field.onto(b, target.color, whole) ??
              (part.every(([l, h], a) => a === j || h > l) ? field.onto(b, target.color, part) : undefined);
            if (!sent) {
              const cut = volumeExitStop(gas, b, whole, obstacles, work);
              if (cut) sent = field.onto(b, target.color, cut);
              if (sent) work.extra++;
            }
            if (!sent) continue;
            next.gasReturns.push({ ...sent, donor: id, donorSide: side, landing: s.id, landingSide: s.side });
            work.attached++;
          }
          work.attachMs += performance.now() - attach;
          break;
        }
      }
    }
  work.ms = performance.now() - begin;
  return work;
}
export function landingAirLower(t, cell) {
  const value = [0, 0, 0];
  if (!t.gasReturns.length) return value;
  // The material is exactly on its own plane. A world interval from
  // authored UV conversion can extend a few ulps beyond that plane.
  const point = cell.slice();
  point[t.d.axis] = t.d.box[t.d.axis];
  for (const law of t.gasReturns) {
    const v = law.returned(point);
    if (v) for (const c of axes) if (v[c] > 0) value[c] = Math.max(0, add(I(value[c]), I(v[c]))[0]);
  }
  return value;
}
