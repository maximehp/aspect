// Compile active terms in the same order as the positive-angular surface reader.
export function sideLaws(packet, arena) {
  const { row, seq, list, index } = arena,
    side = (owner, sign) => 2 * owner + Number(sign < 0),
    groups = new Map();
  const get = (k) => {
    if (!groups.has(k)) groups.set(k, { ribbons: [], traces: [], strips: [], remainder: [] });
    return groups.get(k);
  };
  for (const [type, laws] of [
    ['ribbons', packet.edgeRibbons],
    ['traces', packet.traceContinuations],
    ['strips', packet.mutualStrips],
    ['remainder', packet.shadowRemainder],
  ]) {
    for (const e of laws ?? [])
      for (const s of [0, 1]) {
        if (Math.abs(e.cosine ?? 0) >= 1) throw Error('Degenerate wedge');
        let data;
        if (type === 'ribbons') {
          const spans = e.spans.map((t) => {
            const b = row(t.l, t.r);
            seq(t.start[s]);
            seq(t.end[s]);
            return b;
          });
          const ptr = list(spans);
          data = row(ptr);
          row(...e.exponents);
          row(...(e.amplitude ?? [1, 1, 1]));
        } else if (type === 'traces') {
          const spans = e.spans.map((t) => {
            const b = row(t.l, t.r, t.scale);
            row(...t.left[s]);
            row(...t.right[s]);
            return b;
          });
          const ptr = list(spans);
          data = row(ptr, e.arms?.[s]?.mix ?? e.mix, e.arms?.[s]?.length ?? 0);
          row(...(e.exponents ?? [1, 1, 1]));
        } else {
          const strips = e.strips.map((t) => {
            const ends = t.ends.map((q) => {
              const later = q.later[s],
                count = later[0].length;
              if (later.some((v) => v.length !== count)) throw Error('Unequal continuation degrees');
              const co = seq(Array.from({ length: count }, (_, i) => later.map((v) => v[i])));
              return row(q.t, q.slopes[1 - s], co, count);
            });
            const ptr = list(ends),
              v = row(ptr, t.jump, t.width ?? 0, Number(Boolean(t.isolated)));
            row(...e.reflectance[s].map((r, k) => r * t.flux[1 - s][k]));
            return v;
          });
          const ptr = list(strips);
          data = row(ptr, Number(Boolean(e.enriched)));
          row(...e.strength[0]);
          row(...e.strength[1]);
        }
        const id = row(...e.origin, e.H);
        row(...e.axis, e.length);
        row(...(e.tangent?.[s] ?? e.normals[1 - s]), data);
        row(e.cosine ?? 0);
        get(side(e.ids[s], e.signs[s]))[type].push(id);
      }
  }
  for (const m of packet.surfaceSpectra ?? []) {
    if (m.regular || m.degree > 16) throw Error('Unsupported spectral degree or exempt response');
    let ray = 0;
    if (m.ray) {
      const r = m.ray;
      ray = row(...r.center, r.h);
      row(...r.U, r.a);
      row(...r.V, r.b);
    }
    const co = seq(m.coeff),
      id = row(m.U, m.V, m.length, m.gain);
    row(m.degree, co, ray, Number(Boolean(m.stretched)));
    row(Number(Boolean(m.clear)));
    get(side(m.owner, m.sign)).spectrum = id;
  }
  for (const m of packet.dilationWaves ?? []) {
    if (!m.dilation || m.atoms.length !== m.coeff.length) throw Error('Unsupported material dilation');
    const atoms = m.atoms.map((a, j) => {
      const id = row(a.cut, a.mid, a.width, a.span);
      row(...m.coeff[j]);
      row(a.axis, a.parity);
      const x = [a.cut - 4.4 * a.width, a.cut + 4.4 * a.width],
        y = [a.mid - 4 * a.span, a.mid + 4 * a.span];
      return [id, a.axis ? [...y, ...x] : [...x, ...y]];
    });
    get(side(m.owner, m.sign)).dilation = index(atoms, (r) => r);
  }
  return (k, charts) => {
    const g = get(k),
      m = packet.boxMeans?.find((v) => side(v.owner, v.sign) === k);
    let mean = 0;
    if (m) {
      if (charts.some(([, c]) => c.overlapId != null))
        throw Error('Box mean on an overlap requires its donor exemption');
      if (m.linearRim) throw Error('Missing linear rim moment');
      const bin = index(charts, (c) => {
        const [a, b, d, e] = c.bounds;
        return [a - m.half[0], b + m.half[0], d - m.half[1], e + m.half[1]];
      });
      mean = row(...m.half, m.edgeMass ?? 0, bin);
    }
    const [r, t, s, f] = [g.ribbons, g.traces, g.strips, g.remainder].map((a) => (a.length ? list(a) : 0));
    const caps = [];
    for (const c of packet.capFields ?? []) {
      if (side(c.owner, c.sign) !== k) continue;
      if (c.amplitude || Math.max(c.du, c.dv) > 12) throw Error('Unsupported anchored cap or cap degree');
      const coeff = seq(
        Array.from({ length: c.coeff.length / 3 }, (_, j) => c.coeff.slice(3 * j, 3 * j + 3)),
      );
      const id = row(...c.mid, c.R);
      row(...c.tangent, c.a);
      row(...c.e, c.r);
      row(c.gap, c.du, c.dv, coeff);
      seq(c.rows);
      caps.push(id);
    }
    const capList = caps.length ? list(caps) : 0;
    const id = row(r, t, s, f);
    row(g.spectrum ?? 0, g.dilation ?? 0, mean, capList);
    return id;
  };
}
