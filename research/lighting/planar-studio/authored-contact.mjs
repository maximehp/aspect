// Bind the exact binary64 support of isolated sheet footprints to this
// preparation's own chart indices. The open edge has its own receiving law.
import { prepareSelector } from '../secret-validation/contact-selector.mjs';
import { compactSupport } from '../secret-validation/contact-support-index.mjs';
import { strictEdgeGeometry } from '../secret-validation/footprint-edge-trace.mjs';
import { world } from './charts.mjs';

export function authoredContact(packet) {
  const w = world(packet.room);
  const raw = prepareSelector(packet, w, { clipMixed: true, restoreSplits: 'complete' });
  const index = compactSupport(raw);
  const unresolved = [
    ...raw.unresolved,
    ...index.fallback.map((s) => ({ id: s.id, sign: s.sign, reason: 'Non-axial optical support' })),
  ];
  const edges = [];
  for (const s of index.sides) {
    try {
      edges.push(...strictEdgeGeometry(packet, { w }, [s]));
    } catch (e) {
      unresolved.push({ id: s.id, sign: s.sign, reason: e.message });
    }
  }
  if (!edges.length && !index.sides.length && !unresolved.length) return packet;
  return { ...packet, contactSupport: { index, edges, unresolved } };
}
