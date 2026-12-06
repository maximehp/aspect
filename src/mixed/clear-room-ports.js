// One family of maximal open empty boxes serves every axial material.
// A segment between relative interiors of different faces stays strictly
// inside until contact. A missing port means only that this proof failed.
import { exact, roundedNumber, subQ } from '../authored-scalar.js';
import { interval as I } from '../elementary-interval.js';
const axes = [0, 1, 2];
const contains = (a, b) => a.every(([l, h], j) => l <= b[j][0] && h >= b[j][1]);
const overlap = (a, b) => a.every(([l, h], j) => l < b[j][1] && h > b[j][0]);
const binary = (q) => {
  const v = roundedNumber(q);
  return Number.isFinite(v) && !subQ(exact(v), q).n ? v : undefined;
};
function maximal(rows, b, w) {
  for (let i = rows.length - 1; i >= 0; i--) {
    w.inclusions++;
    if (contains(rows[i], b)) return;
    if (contains(b, rows[i])) rows.splice(i, 1);
  }
  rows.push(b);
}
function discover(hull, blocks, ports, w) {
  let boxes = [hull];
  const touches = (box, p) =>
    box[p.a][Number(p.sign < 0)] === p.plane &&
    p.uv.every((j) => box[j][0] < p.box[j][1] && box[j][1] > p.box[j][0]);
  for (const o of blocks) {
    const next = [];
    for (const b of boxes) {
      w.obstacleTests++;
      if (!overlap(b, o)) {
        maximal(next, b, w);
        continue;
      }
      for (const j of axes)
        for (const e of [0, 1]) {
          const v = o[j][1 - e];
          if (e ? v <= b[j][0] : v >= b[j][1]) continue;
          const cut = b.slice();
          cut[j] = b[j].slice();
          cut[j][e] = v;
          maximal(next, cut, w);
        }
    }
    boxes = next;
  }
  const links = new Map(),
    volumes = [];
  for (const box of boxes) {
    const faces = [];
    for (const p of ports) {
      w.portTests++;
      if (!touches(box, p)) continue;
      const stop = box.map(([l, h], j) =>
        j === p.a ? [p.plane, p.plane] : [Math.max(l, p.box[j][0]), Math.min(h, p.box[j][1])],
      );
      // An overlapping contact at the endpoint itself is ambiguous.
      if (
        blocks.some(
          (o) =>
            o.id !== p.id &&
            o[p.a][0] <= p.plane &&
            p.plane <= o[p.a][1] &&
            p.uv.every((j) => stop[j][0] < o[j][1] && stop[j][1] > o[j][0]),
        )
      )
        continue;
      faces.push({ p, stop });
    }
    if (faces.length) volumes.push({ box, faces });
    for (const a of faces)
      for (const b of faces) {
        if (a.p.id === b.p.id || (a.p.a === b.p.a && a.p.sign === b.p.sign)) continue;
        const key = [a.p.id, a.p.side, b.p.id, b.p.side].join(',');
        if (!links.has(key))
          links.set(key, {
            g: {
              a: a.p.a,
              b: b.p.a,
              donorSign: a.p.sign,
              sign: b.p.sign,
              plane: a.stop[a.p.a],
              targetBox: b.p.box,
              uv: a.p.uv,
            },
            support: { open: [] },
          });
        const list = links.get(key).support.open;
        if (list.some((t) => contains(t.source, a.stop) && contains(t.target, b.stop))) continue;
        list.push({ source: a.stop, target: b.stop });
      }
  }
  return { links, volumes, boxes: boxes.length };
}
const interiors = new WeakMap();
export function clearRoomPorts(sides, sheets, obstacles, hull, cache, interior) {
  const start = performance.now();
  const work = { obstacleTests: 0, inclusions: 0, portTests: 0, reused: false };
  const blocks = obstacles
    .map((o) => {
      const s = sheets[o.receiver];
      const b = s
        ? s.range.map(([l, h], j) => [binary(l) ?? o[j][0], binary(h) ?? o[j][1]])
        : o.map((r) => r.slice());
      b.id = o.receiver ?? -1;
      return b;
    })
    .filter((o) => o.every(([l, h], j) => l <= hull[j][1] && h >= hull[j][0]));
  const ports = [];
  for (const s of sides) {
    const d = s.lamps[0]?.t.d,
      a = d?.axis;
    if (!s.within || s.law || a === undefined) continue;
    // A rotated in-plane rectangle does not fill its axial extent.
    if (![s.chart.axisU, s.chart.axisV].every((v) => v.filter((q) => q.n).length === 1)) continue;
    const plane = binary(d.qbox[a][0]);
    if (plane === undefined) continue;
    const uv = axes.filter((j) => j !== a),
      box = d.qbox.map(([l, h], j) => (j === a ? [plane, plane] : [I(l)[1], I(h)[0]]));
    if (uv.every((j) => box[j][0] < box[j][1]))
      ports.push({ id: s.id, side: s.side, a, sign: d.sign, uv, box, plane });
  }
  const key = JSON.stringify([hull, blocks.map((o) => [o.id, o]), ports]);
  let data = cache?.clearRoomPorts;
  if (data?.key !== key) data = interiors.get(interior);
  if (data?.key === key) work.reused = true;
  else {
    data = { key, ...discover(hull, blocks, ports, work) };
  }
  if (cache) cache.clearRoomPorts = data;
  if (interior) interiors.set(interior, data);
  Object.assign(work, {
    boxes: data.boxes,
    links: data.links.size,
    ports: ports.length,
    keyBytes: key.length,
    ms: performance.now() - start,
  });
  const next = (from, id, side) => data.links.get([from.id, from.side, id, side].join(','));
  next.work = work;
  next.volumes = data.volumes;
  return next;
}
