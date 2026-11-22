// Any independent set of oriented reflective sheets has identically zero
// internal transport. Its exact removal introduces a two-endpoint return
// through each sheet and a corresponding term from its own supplied field.
import { dot } from '../../src/projective-geometry.js';
export function independentSheets(traces, convexPeer) {
  const entries = traces.map((t) => {
    const h = t.normal.map(BigInt),
      p = t.vertices[0].map(BigInt);
    const H = [...h.map((x) => x * p[3]), -dot(h, p)];
    return {
      t,
      H,
      vertices: t.vertices.map((p) => p.map(BigInt)),
      sources: new Map(t.rows.map((r) => [r.source, r])),
      neighbors: new Set(),
    };
  });
  function reaches(a, b) {
    if (a.t.receiver === b.t.receiver) return false;
    const r = a.sources.get(b.t.receiver);
    return (
      r.status !== 'zero' &&
      (r.status !== 'fixed physical aperture' || r.side === b.t.side) &&
      b.vertices.some((p) => dot(a.H, p) > 0n)
    );
  }
  for (const [i, a] of entries.entries())
    for (let j = 0; j < i; j++) {
      const b = entries[j];
      if (reaches(a, b) && reaches(b, a)) {
        a.neighbors.add(b);
        b.neighbors.add(a);
      }
    }
  const key = (a) => JSON.stringify([a.t.vertices, a.t.normal]);
  const pending = new Set(
      entries.filter((a) => convexPeer === undefined || a.sources.get(convexPeer)?.status === 'zero'),
    ),
    eliminated = [];
  // A greedy order suffices for exact elimination. The optical result does
  // not depend on optimal cardinality or any particular ordering.
  while (pending.size) {
    let pick,
      degree = Infinity;
    for (const a of pending) {
      let d = 0;
      for (const b of a.neighbors) if (pending.has(b)) d++;
      if (d < degree || (d === degree && key(a) < key(pick))) {
        pick = a;
        degree = d;
      }
    }
    eliminated.push(pick);
    pending.delete(pick);
    for (const b of pick.neighbors) pending.delete(b);
  }
  return {
    eliminated: eliminated.map((a) => a.t),
    remaining: entries.filter((a) => !eliminated.includes(a)).map((a) => a.t),
    pairs: entries.reduce((n, a) => n + a.neighbors.size, 0) / 2,
  };
}
