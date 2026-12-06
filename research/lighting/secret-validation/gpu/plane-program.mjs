// Lower original coefficient blocks and geometric supports into a single addressable arena.
// Zero is the empty record. Lists contain addresses, never receiver samples.
import { sheetShadow } from './sheet-shadow.mjs';
import { world } from '../../planar-studio/charts.mjs';
import { solidProgram } from './solid-program.mjs';
import { sideLaws } from './side-laws.mjs';
import { coordinateKey, cardinalInterval, chartExtent, darkRectangleKeys } from './coordinate-key.mjs';
// Each supporting tangent to a cylindrical quarter of a rounded box bounds
// its entire shadow from a fixed point lamp. The finite ray test handles rays
// that survive this inexpensive necessary condition.
export function lampTangents(box, lamp, row) {
  const delta = lamp.map((v, k) => v - box.center[k]);
  const local = box.axes.map((axis) => axis.reduce((sum, v, k) => sum + v * delta[k], 0));
  const r = box.radius,
    core = box.halfSize.map((h) => h - r);
  const planes = [];
  for (let along = 0; along < 3; along++) {
    const a = (along + 1) % 3,
      b = (along + 2) % 3;
    for (const sa of [-1, 1])
      for (const sb of [-1, 1]) {
        const x = local[a] - sa * core[a],
          y = local[b] - sb * core[b];
        const d = x * x + y * y;
        if (d <= r * r) continue;
        const tangent = Math.sqrt(d - r * r);
        for (const sign of [-1, 1]) {
          const u = (r * x - sign * tangent * y) / d,
            v = (r * y + sign * tangent * x) / d;
          if (u * sa < 0 || v * sb < 0) continue;
          const world = box.axes[a].map((q, k) => q * u + box.axes[b][k] * v);
          planes.push([...world, -world.reduce((acc, q, k) => acc + q * lamp[k], 0)]);
        }
      }
  }
  const start = row(planes.length);
  for (const plane of planes) {
    row(...plane);
    row(...plane.map((q) => q - Math.fround(q)));
  }
  return start;
}
export function planeProgram(packet, state, { modalDomains = false, shareIndexLists = false, materialOffsets = false, preciseSheets = false } = {}) {
  if (packet.charts.some(c => c.cornerParent !== undefined)) throw Error('Corner blend requires a device lowering');
  const supported = [
    'kind',
    'scene',
    'emitter',
    'anchor_sha256',
    'anchor_file',
    'program',
    'contact',
    'contact_cubic',
    'hidden_pair',
    'signed_material',
    'parallel_ends',
    'contact_selector',
    'footprint_edges',
    'donor_curvature',
  ];
  if (
    Object.keys(state).some((k) => !supported.includes(k)) ||
    (state.contact_selector && !state.contact_selector.index)
  )
    throw Error('GPU lowering does not yet cover this field family');
  const known = [
    'kind',
    'room',
    'charts',
    'domains',
    'options',
    'live',
    'dark',
    'occupiedVolumes',
    'contactSupport',
    'coeff',
    'stats',
    'n',
    'boxMeans',
    'overlapPatches',
    'overlapScales',
    'apertureShapes',
    'apertureMoments',
    'edgeRibbons',
    'traceContinuations',
    'surfaceSpectra',
    'mutualStrips',
    'shadowRemainder',
    'contrastWaves',
    'dilationWaves',
    'capFields',
    'screenResponses',
  ];
  if (Object.keys(packet).some((k) => !known.includes(k)))
    throw Error('Unknown spatial law ' + Object.keys(packet).filter((k) => !known.includes(k)));
  const cells = [[0, 0, 0, 0]];
  const row = (...v) => {
    const i = cells.length;
    cells.push([0, 1, 2, 3].map((k) => v[k] ?? 0));
    return i;
  };
  const seq = (rs) => {
    const i = cells.length;
    for (const v of rs) row(...v);
    return i;
  };
  const reserve = (n) => seq(Array.from({ length: n }, () => []));
  const list = (a) => {
    const base = row(a.length);
    for (let k = 0; k < a.length; k += 4) row(...a.slice(k, k + 4));
    return base;
  };
  // Index lists are immutable, ordered integer addresses in this bank.
  // Content sharing preserves the iteration order, including on chart edges.
  const shared = new Map();
  const indexList = (values) => {
    if (!shareIndexLists) return list(values);
    const key = values.join(',');
    if (!shared.has(key)) shared.set(key, list(values));
    return shared.get(key);
  };
  const index = (a, extent) => {
    const bins = Array.from({ length: 256 }, () => []),
      cell = (t) => Math.max(0, Math.min(15, Math.floor(8 * (t + 1))));
    for (const [id, g] of a) {
      const [l, r, b, t] = extent(g);
      for (let x = cell(l); x <= cell(r); x++)
        for (let y = cell(b); y <= cell(t); y++) bins[16 * x + y].push(id);
    }
    const refs = bins.map((v) => (v.length ? indexList(v) : 0));
    return indexList(refs);
  };
  const sideCount = 2 * (packet.room.rectangles.length + packet.room.roundedBoxes.length);
  const sideBase = reserve(sideCount * 4),
    chartId = new Map(),
    parts = packet.overlapPatches?.map(() => []) ?? [];
  const groups = Array.from({ length: sideCount }, () => ({
    charts: [],
    overlaps: [],
    guards: [],
    contacts: [],
    strict: [],
  }));
  const key = (id, sign) => 2 * id + Number(sign < 0);
  function triplets(flat) {
    return Array.from({ length: flat.length / 3 }, (_, j) => flat.slice(3 * j, 3 * j + 3));
  }
  function materialBlock(c, solid=false) {
    const count=(1+c.degree)**2;
    const values = solid ? Array.from({length:count},(_,j)=>packet.coeff.slice(3*(c.off+j),3*(c.off+j+1))) : triplets(packet.coeff.slice(3*c.off,3*(c.off+count)));
    const block = seq(values);
    // The RGB polynomial ignores the fourth word. The neutral chart can also
    // address the matching polynomial in a contiguous material update.
    if(materialOffsets && values.length) cells[block][3]=c.off;
    return block;
  }
  const curved = state.donor_curvature,
    byOffset = new Map();
  if (curved) {
    if (!curved.materialCharts || curved.seams || curved.relationships || curved.trace_controls)
      throw Error('Unsupported donor curvature law');
    const faces = curved.shapes.map(({ poly, n }) => {
      const at = row(...n, poly.length);
      seq(poly);
      return at;
    });
    for (const { off, j, coordinate, coeff } of curved.patches) {
      if (coeff.length !== 16 || coordinate === undefined)
        throw Error('Invalid material curvature polynomial');
      const at = row(faces[j], ...curved.amplitudes.map((band) => band[coordinate]));
      for (let i = 0; i < 16; i += 4) row(...coeff.slice(i, i + 4));
      if (!byOffset.has(off)) byOffset.set(off, []);
      byOffset.get(off).push(at);
    }
  }
  const faces=world(packet.room).faces;
  for (const c of packet.charts) {
    if (c.buried || c.axes) continue;
    if (!c.bounds) throw Error('Missing sheet chart bounds');
    const coeff = materialBlock(c);
    const exempt = c.publishedResponse ? seq(triplets(c.publishedResponse)) : 0;
    let polar = 0;
    if (c.polarSheet) {
      const z = c.polarSheet;
      if (z.angular) throw Error('Unsupported varying conic longitude');
      const radial = (edge) => (typeof edge === 'number' ? [edge, 0, 0, 0] : [...edge, 1]);
      polar = row(...z.origin, z.a, z.b);
      row(...z.inv.flat());
      row(...radial(z.lo));
      row(...radial(z.hi));
      row(...(c.polarLocal ?? [-1, 1, -1, 1]));
      row(z.radialWarp ?? 0);
    }
    const quad = c.uvQuad ? seq(c.uvQuad) : 0,
      curvature = byOffset.has(c.off) ? list(byOffset.get(c.off)) : 0;
    const id = row(...c.bounds);
    row(coeff, c.degree, Number(c.dead), Number(c.overlapId != null));
    row(quad, exempt, curvature, polar);
    if (preciseSheets) {
      const f = faces[c.owner], dual = [f.dualU, f.dualV];
      const axes = dual.map(v => v.findIndex(x => x !== 0));
      const cardinal = !quad && !polar && dual.every(v => v.filter(x => x !== 0).length === 1);
      if (cardinal) {
        const scale = axes.map((a, k) => 1 / dual[k][a]);
        const ends = c.bounds.map((b, j) => f.center[axes[j >> 1]] + b * scale[j >> 1]);
        row(...axes.map(a => a + 1), ...scale.map((v, k) => 2 / (v * (c.bounds[2*k+1] - c.bounds[2*k]))));
        row(...ends);
        row(...ends.map(x => x - Math.fround(x)));
        row(...coordinateKey(ends[0]));
        row(...coordinateKey(ends[2]));
        for (let k = 0; k < 2; k++) {
          const pair = ends.slice(2*k, 2*k+2), tolerance = Math.abs(scale[k]) * 1e-12;
          row(...coordinateKey(Math.min(...pair) - tolerance));
          row(...coordinateKey(Math.max(...pair) + tolerance));
        }
      } else row(0);
    }
    groups[key(c.owner, c.sign)].charts.push([id, c]);
    chartId.set(c, id);
    if (c.overlapId != null) parts[c.overlapId].push(id);
  }
  const pairs = (m) => m?.pairs.map((p) => seq(p.rows)) ?? [];
  const shapes = pairs(packet.apertureShapes),
    moments = pairs(packet.apertureMoments);
  const shapeMap = new Map(packet.apertureShapes?.patches.map((s) => [s.id, s]));
  const momentMap = new Map(packet.apertureMoments?.patches.map((s) => [s.id, s]));
  for (const [j, g] of (packet.overlapPatches ?? []).entries()) {
    const s = shapeMap.get(j),
      m = momentMap.get(j);
    let sr = 0,
      mr = 0;
    if (s) {
      const pol = seq(s.poly.map((x) => [x])),
        cov = s.coverage ? seq(triplets(s.coverage)) : 0;
      sr = row(shapes[s.pair], pol, cov);
      row(...s.amp);
    }
    if (m) {
      const co = seq(triplets(m.coeff));
      mr = row(moments[m.pair], co);
    }
    const ps = list(parts[j]),
      id = row(...g.bounds);
    row(...g.w);
    row(ps, sr, mr);
    groups[key(g.owner, g.sign)].overlaps.push([id, g]);
  }
  function wave(m) {
    if (!m.depth || m.kind !== 'material' || !m.parity || m.dilation) return -1;
    const co = seq(m.coeff),
      atoms = [];
    for (const [j, a] of m.atoms.entries()) {
      const id = row(a.cut, a.mid, a.width, a.span);
      row(a.axis, co + 4 * j);
      const perp = [a.cut - 16 * m.depth * a.width, a.cut + 16 * m.depth * a.width],
        along = [a.mid - a.span, a.mid + a.span];
      atoms.push([id, a.axis ? [...along, ...perp] : [...perp, ...along]]);
    }
    const bins = index(atoms, (a) => a);
    return row(bins, m.depth, m.slow ? m.n : 0, co + 4 * atoms.length);
  }
  const solids = solidProgram(packet, state, { row, seq, list, materialBlock });
  const spatial = sideLaws(packet, { row, seq, list, index });
  const shadows = packet.room.rectangles.map((s) => sheetShadow(s, packet.room.lightPosition, row));
  const silhouettes = packet.room.roundedBoxes.map((b) => lampTangents(b, packet.room.lightPosition, row));
  const faceExtents = faces.map((f) => {
    const u = chartExtent(f.center, f.dualU),
      v = chartExtent(f.center, f.dualV);
    if (!u || !v) return 0;
    const at = row(
      f.dualU.findIndex((x) => x !== 0),
      f.dualV.findIndex((x) => x !== 0),
    );
    for (const cut of [...u, ...v]) row(...cut);
    return at;
  });
  const contact = state.contact;
  if (String(contact.degrees ?? [1, 2]) !== '1,2') throw Error('Unsupported contact degree');
  for (const [j, e] of contact.edges.entries())
    for (const side of [0, 1]) {
      if (e.donorHeight || e.finiteEnds || e.sections) throw Error('Unsupported contact profile');
      const r = packet.room.rectangles[e.ids[side]];
      if (!r) throw Error('Unexpected curved interior contact');
      const a = r.axisU,
        b = r.axisV,
        n = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
      const g =
        groups[
          key(
            e.ids[side],
            n.reduce((v, x, k) => v + x * e.normals[side][k], 0),
          )
        ];
      const clear = (e.clearance ?? []).map(({ intervals, radius }) => {
        const rec = row(radius, intervals.length);
        for (const section of intervals) {
          row(section.lo, section.end);
          row(...section.q);
        }
        return rec;
      });
      const cl = clear.length ? list(clear) : 0;
      const id = row(...e.origin, e.H);
      row(...e.axis, e.length);
      row(...e.tangent[side]);
      row(...e.powers);
      for (let k = 0; k < 6; k++) row(...contact.amplitudes.map((band) => band[6 * (2 * j + side) + k]));
      row(...(e.span ?? [0, 0]), e.cosine ?? 0, cl);
      const interval = cardinalInterval(e.origin, e.axis, e.length);
      row(...e.origin.map((z) => z - Math.fround(z)), interval ? interval.k + 1 : 0);
      if (interval) {
        row(...interval.lo);
        row(...interval.hi);
        const end = e.origin[interval.k] + e.axis[interval.k] * e.length;
        row(end, end - Math.fround(end));
      }
      g.contacts.push(id);
    }
  for (const e of state.footprint_edges?.edges ?? []) {
    const v = row(e.axis, e.lateral, e.vertical, e.donor);
    row(e.orientation);
    for (const c of [e.cut, e.level, Math.min(e.start, e.end), Math.max(e.start, e.end)])
      row(...coordinateKey(c));
    groups[key(e.id, e.sign)].strict.push(v);
  }
  for (const sel of state.contact_selector?.index.sides ?? []) {
    const g = groups[key(sel.id, sel.sign)],
      ordered = packet.charts.filter((c) => c.owner === sel.id && c.sign === sel.sign);
    const table = (cuts, ids) => {
      const start = row(cuts.length);
      for (let i = 0; i < cuts.length; i++) {
        row(...coordinateKey(cuts[i]));
        row(ids[i]);
      }
      return start;
    };
    const cols = sel.table.rows.map((r) =>
      table(
        r.vs,
        r.ids.map((i) => (i < 0 ? 0 : chartId.get(ordered[i]))),
      ),
    );
    const header = table(
      sel.table.xs,
      sel.table.ids.map((i) => cols[i]),
    );
    g.selector = row(...sel.axes, header);
  }
  for (const [k, g] of groups.entries()) {
    const id = k >> 1,
      sg = k % 2 ? -1 : 1,
      sel = (v) => v?.find((v) => v.owner === id && v.sign === sg);
    const ci = index(g.charts, (c) => c.bounds);
    const oi = index(g.overlaps, (g) => {
      const [a, b, c, d] = g.bounds,
        w = g.w;
      return [a - w[0], b + w[1], c - w[2], d + w[3]];
    });
    const scale = sel(packet.overlapScales);
    let sc = 0;
    if (scale) {
      sc = seq(scale.rows);
      row(...scale.norm, scale.h);
    }
    const mat = state.signed_material,
      positive = mat.empty_negative_trial ? [1, 1, 1] : mat.scale[k];
    const negative = mat.empty_negative_trial ? [0, 0, 0] : mat.negative[k];
    const material = row(...positive, Number(mat.shape === 'geometric-mean'));
    row(...negative);
    const waves = sel(packet.contrastWaves),
      wv = waves ? wave(waves) : 0;
    const flags = !!(
      wv < 0 ||
      id >= packet.room.rectangles.length ||
      state.contact_selector?.index.fallback.some((s) => s.id === id && s.sign === sg)
    );
    const polys = (packet.dark[id]?.[k % 2] ?? []).map((poly) => {
      const keys = modalDomains && darkRectangleKeys(faces[id], poly);
      const bounds = keys ? seq(keys) : 0;
      const start = row(poly.length, bounds);
      seq(poly);
      return start;
    });
    const shape = packet.room.rectangles[id] ?? packet.room.roundedBoxes[id - packet.room.rectangles.length];
    const emission = (shape.emission ?? []).map((t) => {
      if (t.powers.some((n) => n < 0 || !Number.isInteger(n))) throw Error('Invalid emission powers');
      const rec = row(...t.powers);
      row(...t.rgb);
      return rec;
    });
    cells[sideBase + 4 * k + 3] = [
      solids.get(id) ?? 0,
      list(emission),
      shadows[id] ?? silhouettes[id - packet.room.rectangles.length] ?? 0,
      faceExtents[id] ?? 0,
    ];
    cells[sideBase + 4 * k] = [ci, oi, sc, material];
    cells[sideBase + 4 * k + 2] = [
      g.selector ?? 0,
      list(g.contacts),
      list(g.strict),
      packet.occupiedVolumes?.[id]?.length ? list(packet.occupiedVolumes[id]) : 0,
    ];
    cells[sideBase + 4 * k + 1] = [spatial(k, g.charts), Math.max(0, wv), Number(flags), list(polys)];
  }
  cells[0][1] = sideCount / 2;
  if (sideBase !== 1) throw Error('Side header must follow the empty record');
  if (cells.length >= 2 ** 24) throw Error('GPU address exceeds exact f32 integer range');
  return Float32Array.from(cells.flat());
}
