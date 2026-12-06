import { interval as I, add, mul, div } from '../elementary-interval.js';

import { composeRotation } from './sphere-rotation-aperture.js';

// Backward from one polarization, an unpolarized boundary of unit
// brightness fills every accepted mode. The total surviving mass M is
// known before asking which source is visible. If an emitter of brightness
// L supplies at least g*L, that same fraction g cannot carry the brighter
// ceiling P. Its guaranteed deficit is g*(P-L), including plate and air.
export function sphereLineResponse(glass, lamps, peak, donations = [], sources = []) {
  if (!glass) return;
  const drives = Array.from(lamps, ([id, light]) => ({
    id,
    light,
    read: glass.directEmitter(id)?.read,
  })).filter((r) => r.read);
  if (!drives.length) return;
  const shared = composeRotation([...drives, ...donations].map((r) => r.read));
  if (!shared) return;
  // Stop each incident history at the first redistribution, interior
  // redirect or emitter. Only a straight emitter can exceed the common
  // ceiling. A missing aperture proof pays the entire lamp peak.
  const background = peak.map((p, c) => {
    let total = I(0);
    for (const [id, light] of lamps) {
      const source = drives.some((d) => d.id === id) && sources.find((s) => s.id === id);
      const cap = source?.envelope?.[c]?.M ?? 1;
      if (light[c]) total = add(total, mul(I(light[c]), I(cap)));
    }
    return Math.min(p, total[1]);
  });
  function bounds({ values, capacity }) {
    const rows = drives.map(({ light }, i) => ({ light, value: values[i] }));
    const matte = donations.map(({ ceiling }, i) => ({ ceiling, value: values[drives.length + i] }));
    function mode(pol, c) {
      if (!peak[c]) return I(0);
      const survival = capacity ? I(capacity[pol][c]) : rows[0].value[pol][c].survival;
      let low = 0,
        high = mul(survival, I(peak[c]))[1];
      let limited = mul(survival, I(background[c]))[1];
      for (const { light, value } of rows) {
        if (!light[c]) continue;
        const radiance = value[pol][c].radiance;
        const change = add(I(light[c]), I(-background[c]));
        limited = add(I(limited), mul(change, div(radiance, I(light[c]))))[1];
        const guaranteed = radiance[0];
        if (!(light[c] > 0 && guaranteed > 0)) continue;
        low = Math.max(0, add(I(low), I(guaranteed))[0]);
        const deficit = mul(div(I(guaranteed), I(light[c])), add(I(peak[c]), I(-light[c])));
        high = add(I(high), I(-Math.max(0, deficit[0])))[1];
      }
      // A first matte landing and direct emitter admission are disjoint.
      for (const { value, ceiling } of matte) {
        if (!value) continue;
        const credit = value.lower[pol][c];
        if (credit) low = Math.max(0, add(I(low), I(credit))[0]);
        // The surviving straight fraction lands on this matte even
        // outside its illuminated strips. Charge the deficit once
        // across all emitters that drive the same physical surface.
        if (ceiling && value.contact) {
          const gap = add(I(peak[c]), I(-ceiling[c]))[0];
          const mass = value.contact[pol][c];
          if (gap > 0 && mass > 0) high = add(I(high), I(-mul(I(gap), I(mass))[0]))[1];
          const remaining = add(I(background[c]), I(-ceiling[c]))[0];
          if (remaining > 0 && mass > 0) limited = add(I(limited), I(-mul(I(remaining), I(mass))[0]))[1];
        }
      }
      return [low, Math.min(peak[c], high, limited)];
    }
    const bands = peak.map((p, c) => (p ? mul(I(0.5), add(mode('s', c), mode('p', c))) : I(0)));
    return [bands.map((b) => Math.max(0, b[0])), bands.map((b, c) => Math.min(peak[c], b[1]))];
  }
  function response(orbit) {
    if (!orbit) return;
    const measure = orbit.measure;
    return {
      ...(!measure && { bounds: bounds(orbit) }),
      collect(receiver) {
        const range = bounds(orbit.collect(receiver));
        if (!measure) return { bounds: range };
        const power = range.map((rgb, e) => rgb.map((x) => (x ? Math.max(0, mul(I(x), measure)[e]) : 0)));
        return { bounds: range, power, measure };
      },
    };
  }
  const line = (offset, outgoing) => {
    const orbit = shared.fromLine(offset, outgoing);
    return orbit && bounds(orbit);
  };
  line.directional = (normal, outgoing) => response(shared(normal, outgoing));
  line.fromLine = (offset, outgoing) => response(shared.fromLine(offset, outgoing));
  line.family = (domain) => response(shared.family(domain));
  return line;
}
