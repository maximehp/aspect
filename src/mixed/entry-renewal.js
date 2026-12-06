// On an uninterrupted emitter line, the gate transmits tint*(1-R)
// and returns at most R*M from the room, in either polarization.
// Its incoming interior direction cannot be another direct lamp line.
// M also encloses every redirect and redistribution in normalized
// radiance. Passive continuations then preserve this comparison.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const one = I(1);
const times = (x, y) => mul(I(x), I(y))[1];
const plus = (x, y) => add(I(x), I(y))[1];
const complement = (x) => Math.max(0, sub(one, I(x))[1]);
const root = ([a, b]) => {
  const d = sub(one, I(b))[0];
  return d > 0 ? Math.min(1, div(I(a), I(d))[1]) : 1;
};
const at = ([a, b], x) => Math.min(1, plus(a, times(b, x)));
const law = ({ rho, p }) => [times(rho, p), times(rho, complement(p))];

// For M above the air reset, a convex flight is bounded by the
// maximum at zero survival or at T. Alternatively pay a separately
// proved integral of the gas source over the physical connector.
// Both tests increase with the gate value, so check only the two
// reflection endpoints. Solve the minimum of affine comparisons
// by taking the smaller required supersolution at each endpoint.
export function entryRenewal(resets, entries) {
  const maps = resets.map(law),
    air = maps[0];
  const policies = entries.map(({ T, reflect, tint, gas = Infinity, active = true }) =>
    !active
      ? []
      : reflect.map((R) => {
          const a = times(T, times(tint, complement(R))),
            b = times(T, R);
          const ordinary = [plus(a, times(complement(T), air[0])), plus(b, times(complement(T), air[1]))];
          if (!(gas >= 0 && Number.isFinite(gas))) return ordinary;
          const priced = [plus(a, gas), b];
          return root(ordinary) <= root(priced) ? ordinary : priced;
        }),
  );
  const M = Math.max(...maps.map(root), ...policies.flat().map(root));
  const upper = maps.map((m, i) => Math.min(resets[i].rho, at(m, M)));
  return {
    M,
    air: upper[0],
    outside: Math.max(...upper),
    values: policies.map((p) => Math.min(M, Math.max(upper[0], ...p.map((m) => at(m, M))))),
  };
}

export function gateFlight(start, end, axis, medium, plate, profile, source) {
  const d = start.map((r, j) => sub(r, end[j]));
  const mag = ([l, h]) => [Math.max(0, l, -h), Math.max(-l, h)];
  const length = sqrt(d.reduce((v, x) => add(v, mul(mag(x), mag(x))), I(0)));
  if (!(length[0] > 0)) return;
  // All direct connectors have the same direction on both sides
  // of the plate. The distant source often restricts the incidence
  // much more tightly than independent gate and owner endpoints.
  const mu = div(mag(d[axis]), length);
  if (source) {
    const v = source.map((x, j) => mag(sub(x, end[j])));
    const norm = sqrt(v.reduce((s, x) => add(s, mul(x, x)), I(0)));
    if (norm[0] > 0) {
      const q = div(v[axis], norm);
      mu[0] = Math.max(mu[0], q[0]);
      mu[1] = Math.min(1, mu[1], q[1]);
      if (mu[0] > mu[1] || !(mu[1] > 0)) return;
      length[0] = Math.max(length[0], div(mag(d[axis]), I(mu[1]))[0]);
      if (mu[0] > 0) length[1] = Math.min(length[1], div(mag(d[axis]), I(mu[0]))[1]);
      if (length[0] > length[1]) return;
    }
  }
  const reflect = plate.range([Math.max(0, mu[0]), Math.min(1, mu[1])], true);
  const loss = medium.absorption.map((a, c) =>
    complement(beerEnclosure(times(plus(a, medium.scattering[c]), length[1]))[0]),
  );
  const gas = profile?.upper(start, end, length[1], loss, length[0], false, end);
  const survival = medium.absorption.map((a, c) =>
    Math.min(1, beerEnclosure(Math.max(0, mul(add(I(a), I(medium.scattering[c])), I(length[0]))[0]))[1]),
  );
  return { length, mu, reflect, gas, survival };
}

export function bindEntry(lamp, data, medium, plate, tint, profile) {
  if (!data || !tint?.every((x) => x >= 0 && x <= 1)) return;
  const { rows, resets, k, source } = data;
  const flights = rows.map((r) => r.start && gateFlight(r.start, r.end, k, medium, plate, profile, source));
  const prior = lamp.envelope;
  const tightened = prior.map((old, c) => {
    const entries = rows.map((r, j) => {
      const f = flights[j],
        active = r.transmission[c] > 0;
      return {
        active,
        T: Math.min(r.transmission[c], f?.survival[c] ?? 1),
        reflect: f?.reflect ?? [0, 1],
        tint: f ? tint[c] : 1,
        gas: f?.gas?.[c],
      };
    });
    const next = entryRenewal(
      resets.map((r) => ({ rho: r.rho[c], p: r.p[c] })),
      entries,
    );
    return {
      M: Math.min(old.M, next.M),
      air: Math.min(old.air, next.air),
      outside: Math.min(old.outside, next.outside),
      entries: old.entries.map((e, j) => ({ ...e, value: Math.min(e.value, next.values[j]) })),
    };
  });
  lamp.envelope = tightened;
  return { flights, prior: prior.map((e) => e.M), next: tightened.map((e) => e.M) };
}
