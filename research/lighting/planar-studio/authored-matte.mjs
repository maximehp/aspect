// One authored-geometry preparation for sheets and rounded matte objects.
// The bulk transfer is registered and collectively settled at every change of basis.
import { compile } from './backend.mjs';
import { closeSolidCharts } from './close-solid-charts.mjs';
import { conformContacts } from './contact-charts.mjs';
import { quadraticCurvedCharts } from './enrich.mjs';
import { bind } from './field.mjs';
import { authoredContact } from './authored-contact.mjs';
import { positiveMatte } from './positive-matte.mjs';
import { researchWork } from './work-counts.mjs';

const grading = {
  degree: 2,
  solidDegree: 1,
  directions: 256,
  features: true,
  rims: false,
  split: 1,
  seed: 6031,
  positive: true,
  finiteDonorEnds: true,
  matchUnchangedRays: true,
  stripEnds: 'move',
  familyLayers: true,
  sheetDirections: 1024,
  balance: true,
  graded: true,
  inwardEnds: true,
  preserveReceiverRays: true,
  sourceTails: true,
  flatPairDrive: 'near-lamp',
};

export function prepareAuthoredMatte(room, { closeSolids = true } = {}) {
  const start = performance.now(), before = { ...researchWork }, stages = [];
  let packet;
  function settle(options, prior = packet, reuse = false) {
    packet = compile(room, options, prior, null, reuse);
    const { solver, ...stats } = packet.stats;
    const solves = solver.directSolvesPerChannel.reduce((a, b) => a + b, 0);
    stages.push({ ...stats, solver, collectiveSolves: solves, newGeometryFactors: solves });
  }
  settle(grading);
  const refinement = { ...grading, balancedAudit: true, enrichFraction: 0.35, auditDirections: 256 };
  settle(refinement);
  const second = { ...refinement, enrichFraction: 0.08 };
  settle(second);
  let options = second;
  const pilot = bind(packet);
  const contacts = conformContacts(pilot.w, packet, true);
  if (contacts.contactSplits) {
    options = { ...options, sheetContactBasis: true };
    settle(options);
  }
  const field = bind(packet);
  if (quadraticCurvedCharts(field.w, packet, field, 0.15).raised) {
    settle({ ...options, quadraticCurves: 0.15 });
  }
  if (closeSolids) {
    const selection = closeSolidCharts(bind(packet).w, packet);
    if (selection.splits) {
      const selected = { ...packet, charts: selection.charts };
      settle(packet.options, selected, true);
    }
  }
  const result = authoredContact(positiveMatte(packet));
  result.stats = {
    ...result.stats,
    rank: result.coeff.length / 3,
    stages,
    preparationMs: performance.now() - start,
    oneLegIntegrations: researchWork.oneLegIntegrations - before.oneLegIntegrations,
    collectiveSolves: stages.reduce((sum, s) => sum + s.collectiveSolves, 0),
    newGeometryFactors: stages.reduce((sum, s) => sum + s.newGeometryFactors, 0),
    peakSolverRSSBytes: Math.max(...stages.map((s) => s.solver.peakRSSBytes)),
    coefficientBytes: result.coeff.length * 8,
  };
  return result;
}
