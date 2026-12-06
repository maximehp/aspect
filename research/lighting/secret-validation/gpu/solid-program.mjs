// Native rounded-box material families, indexed by nonzero signed normal axes.
import { compileScreenCharts } from '../compiled-screen-field.mjs';
import { referenceGeometry } from '../../../../scripts/reference-geometry.mjs';
import { corners } from '../../planar-studio/wall-study/screened-donor.mjs';
export function solidProgram(packet, state, { row, seq, list, materialBlock }) {
  const faces = referenceGeometry(packet.room).faces;
  const { charts } = compileScreenCharts(packet, faces);
  const screens = new Map(),
    rects = new Map();
  function rectangle(id) {
    if (!rects.has(id)) {
      const face = faces[id],
        record = row(...face.center);
      row(...face.normal);
      seq(corners(face));
      rects.set(id, record);
    }
    return rects.get(id);
  }
  function screen(spec) {
    if (!spec) return 0;
    if (!screens.has(spec)) {
      const { s, field } = spec;
      const a = rectangle(s.screen),
        b = rectangle(s.donor);
      const sectors = field.map((f) => {
        if (Math.max(f.du, f.dv, f.de) > 8) throw Error('Unsupported Bernstein degree');
        const coeff = seq(
          Array.from({ length: f.coeff.length / 3 }, (_, i) => f.coeff.slice(3 * i, 3 * i + 3)),
        );
        const id = row(f.du, f.dv, f.de, f.n);
        row(f.h, coeff);
        return id;
      });
      const idx = list(sectors),
        id = row(...s.bounds);
      row(a, b, Number(s.angular), idx);
      screens.set(spec, id);
    }
    return screens.get(spec);
  }
  const cuts = new Map();
  function cutPlane(c, axis, limit) {
    const k = c.free[axis];
    if (k === undefined || Math.abs(limit) === 1) return 0;
    const key = [c.owner, k, limit].join('/');
    if (!cuts.has(key)) {
      const box = packet.room.roundedBoxes[c.owner - packet.room.rectangles.length];
      const A = box.axes[k],
        h = box.halfSize[k] - box.radius;
      const plane = [...A, -A.reduce((v, a, i) => v + a * box.center[i], h * limit)];
      const id = row(...plane);
      row(...plane.map((q) => q - Math.fround(q)));
      cuts.set(key, id);
    }
    return cuts.get(key);
  }
  const families = new Map();
  for (const c of packet.charts) {
    if (!c.axes || c.buried) continue;
    if (c.endQuad || c.angularBase) throw Error('Unsupported transformed curved chart');
    let bank = families.get(c.owner);
    if (!bank) {
      bank = new Map();
      families.set(c.owner, bank);
    }
    const code = c.axes.reduce((v, a, i) => v + 3 ** a * (c.signs[i] > 0 ? 2 : 1), 0);
    const family = bank.get(code) ?? [];
    bank.set(code, family);
    const co = materialBlock(c,true);
    const lookup = screen(charts.get(c));
    const bounds = c.localBounds ?? [-1, 1, -1, 1];
    const planes = bounds.map((cut, i) => cutPlane(c, Math.floor(i / 2), cut));
    const id = row(...(c.localBounds ?? [-1, 1, -1, 1]));
    row(co, c.degree, Number(c.dead), Number(Boolean(c.latitude)));
    row(lookup, ...(c.warpBase ?? [0, 0, 0]));
    row(...planes);
    family.push(id);
  }
  const by = new Map();
  for (const [owner, fams] of families) {
    const refs = Array(27).fill(0);
    for (const [code, parts] of fams) refs[code] = list(parts);
    const all = list(refs);
    const strip = state.contact.strip,
      ends = state.parallel_ends;
    const narrow = [],
      broad = [];
    for (const [j, p] of (strip?.pairs ?? []).entries()) {
      if (p.receiver !== owner) continue;
      if (strip.profile) throw Error('Unsupported profiled end correction');
      const id = row(...p.center, p.length);
      row(...p.n, p.width);
      row(...p.axis);
      row(...p.wide);
      for (const i of [2 * j, 2 * j + 1]) row(...strip.amplitudes.map((band) => band[i]));
      narrow.push(id);
    }
    for (const e of ends?.relationships ?? []) {
      if (e.id !== owner) continue;
      if (e.strip) throw Error('Unsupported finite-width terminal');
      const id = row(...e.center, e.halfThickness);
      row(...e.n, e.span);
      row(...e.long);
      for (let k = 0; k < 3; k++) row(...ends.amplitudes.map((band) => band[e.coordinate + k]));
      broad.push(id);
    }
    const strips = list(narrow),
      endsId = list(broad);
    const charts = packet.charts.filter((c) => c.owner === owner && c.axes);
    const orient = charts[0].normalFrame;
    if (charts.some((c) => JSON.stringify(c.normalFrame) !== JSON.stringify(orient)))
      throw Error('Changing normal frame within a material family');
    by.set(owner, row(all, strips, endsId, orient ? seq(orient) : 0));
  }
  return by;
}
