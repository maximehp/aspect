// The fixed anchor keeps its geometry and source. The current pose uses
// its own primary and shadow predicates, source supply and response gains.
import { sheetShadow } from './sheet-shadow.mjs';
import { geometry } from './geometry.mjs';
import { lampTangents } from './plane-program.mjs';
export function residentPose(
  old,
  compiled,
  room,
  gains,
  localized = false,
  fillets = false,
  driveTable = 0,
  spatial = [],
) {
  const oldGeo = geometry(old),
    newGeo = geometry(room);
  if (oldGeo.length !== newGeo.length) throw Error('Different shape layout');
  const count = oldGeo.length / 44,
    base = compiled.length / 4;
  const data = [],
    row = (...v) => {
      const i = base + data.length / 4;
      data.push(v[0] ?? 0, v[1] ?? 0, v[2] ?? 0, v[3] ?? 0);
      return i;
    };
  row(...old.lightPosition);
  row(...old.lampRGB, driveTable);
  for (let i = 0; i < count; i++) row();
  const oldShapes = [...old.rectangles, ...old.roundedBoxes],
    newShapes = [...room.rectangles, ...room.roundedBoxes];
  let at = 0;
  for (const [i, shape] of newShapes.entries()) {
    const gain = base + data.length / 4;
    for (
      let k = 0;
      k < (shape.axes ? (fillets ? 18 : 6) : typeof spatial[i] === 'string' ? 4 : spatial[i] ? 8 : 2);
      k++
    )
      row(...gains[at++]);
    let hull = 0;
    if (shape.axes) {
      hull = lampTangents(shape, room.lightPosition, row);
      const end = hull + 49;
      while (base + data.length / 4 < end) row();
      if (base + data.length / 4 !== end) throw Error('Unexpected number of supporting tangents');
    } else {
      hull = sheetShadow(shape, room.lightPosition, row);
    }
    const moved =
      shape.axes &&
      JSON.stringify([shape.axes, shape.center]) !== JSON.stringify([oldShapes[i].axes, oldShapes[i].center]);
    if (moved && localized) data[3] = localized === 'changed-mass' ? 2 : 1;
    data.splice(
      4 * (2 + i),
      4,
      gain,
      hull,
      Number(Boolean(moved)),
      shape.axes ? Number(Boolean(fillets)) : typeof spatial[i] === 'string' ? 3 : spatial[i] ? 2 : 0,
    );
  }
  if (at !== gains.length) throw Error('Incorrect number of response gains');
  const bank = new Float32Array(compiled.length + data.length);
  bank.set(compiled);
  bank.set(data, compiled.length);
  bank[2] = count;
  bank[3] = base;
  const geo = new Float32Array(2 * newGeo.length);
  geo.set(newGeo);
  geo.set(oldGeo, newGeo.length);
  return { geo, bank };
}

// Send contiguous changed records only. Word comparisons preserve signed zero.
export function changedRecords(before, after, batchWrites = false) {
  const ranges = [];
  let changedWords = 0;
  for (const [name, width] of [['geo', 44], ['bank', 4]]) {
    const a = before[name], b = after[name];
    if (a.length % width || b.length % width)
      throw Error('Incomplete ' + name + ' record in field update');
    if (name === 'geo' && a.length !== b.length)
      throw Error('A different geometry layout requires a fresh device binding');
    if (a === b) continue;
    const A = new Uint32Array(a.buffer, a.byteOffset, a.length);
    const B = new Uint32Array(b.buffer, b.byteOffset, b.length);
    let start = -1;
    for (let j = 0; j <= b.length; j += width) {
      let changed = false;
      if (j < b.length) {
        for (let k = j; k < j + width; k++) {
          if (A[k] !== B[k]) { changed = true; break; }
        }
      }
      if (changed && start < 0) start = j;
      if (!changed && start >= 0) {
        ranges.push({name, start, end: j});
        changedWords += j - start;
        start = -1;
      }
    }
  }
  // A broad edit can issue thousands of device writes for runs separated by
  // a single unchanged record. Copy those words verbatim from the new bank.
  // Keep sparse edits minimal and cap extra upload traffic on dense edits.
  let allowance = batchWrites && ranges.length >= 256 ? Math.floor(changedWords / 16) : 0;
  const joined = [];
  for (const range of ranges) {
    const last = joined.at(-1);
    const gap = last?.name === range.name ? range.start - last.end : Infinity;
    if (gap <= 16 && gap <= allowance) {
      last.end = range.end;
      allowance -= gap;
    } else joined.push(range);
  }
  return joined.map(({name, start, end}) => ({name, start, words: after[name].slice(start, end)}));
}

export function applyRecords(state, records) {
  const next = { geo: state.geo.slice(), bank: state.bank.slice() };
  for (const { name, start, words } of records) {
    if (start + words.length > next[name].length) {
      const grown = new Float32Array(start + words.length);
      grown.set(next[name]);
      next[name] = grown;
    }
    next[name].set(words, start);
  }
  return next;
}
