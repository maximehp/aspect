import {
  exact,
  roundedNumber,
  addQ,
  subQ,
  mulQ,
  divQ,
  dotQ as qdot,
  crossQ as qcross,
  absQ,
} from './authored-scalar.js';
import { sheetChart } from './sheet-geometry.js';
import { supportForm, planeExtrema } from './shape-support.js';
// Publication requires a scene-wide proof, independent of the camera.
import { obstructed } from './optical-incidence.js';
import { kernelExpression, squaredLamp } from './transfer-density.js';
import { validateEmission, emissionExpression, emissionAt } from './spatial-emission.js';
import { transferIntegral, equilibriumSolve, lightWork } from './light-work.js';
import { opticalTopology } from './optical-topology.js';
import { convexEnclosure, opticalReachability, chordBlockers } from './optical-reachability.js';
import { matchedRadiance } from './constant-domain.js';
import * as range from './elementary-interval.js';
import { commonField, rationalField } from './quadratic-scalar.js';
import { roundedPositive } from './rounded-elementary.js';
import { rectangleExpression, rectangleGain, rectangleRange } from './rectangle-aperture.js';
import {
  sheetForms,
  compileIncidence,
  bindIncidence,
  zeroExchange,
  overlappingSheets,
  materialSide,
} from './optical-incidence.js';
import { horizonRelationship, directSheetDisplay, parallelRelationship, settleParallelRelationship } from './parallel-feedback.js';
import { horizonApertures, skewAperture, polygonGain, polygonRange } from './polygon-aperture.js';
import { convexPanelRelationship, sameConvexMaterials } from './convex-panel-response.js';
import { panelExpression, panelRange } from './panel-observation.js';
import { sphereExpression, sphereGain } from './sphere-aperture.js';
const zero = Object.freeze([0, 0, 0]);
const darkTrace = { constant: zero, exactConstant: zero.map(exact) };
const publications = new WeakSet();
function freeze(value) {
  if (value && typeof value === 'object' && !Object.isFrozen(value)) {
    Object.values(value).forEach(freeze);
    Object.freeze(value);
  }
  return value;
}
export function assertPublished(field) {
  if (!publications.has(field)) throw Error('A complete compiled scene field is required');
}
const unavailable = (reason) => ({ published: false, reason });
const parallel = (a, b) => qcross(a, b).every((v) => !v.n);
const difference = (a, b) => a.map((v, k) => subQ(v, b[k]));
const nonzero = (s) => s.emission?.some((t) => t.rgb.some((x) => x !== 0));

// On aligned parallel rectangles, every physical blocker limit on the
// emitting plane is affine in the receiver coordinate. Compile their union
// into signed corner expressions once. The corner primitive has no free integral.
function finiteEmitter(receiver, source, shapes, geometry) {
  if (receiver.axes || source.axes) return null;
  const src = sheetChart(source),
    dst = sheetChart(receiver);
  const U = src.axisU,
    V = src.axisV,
    N = qcross(U, V);
  const aligned = (s) => !qdot(N, s.axisU).n && !qdot(N, s.axisV).n;
  if (!aligned(dst)) {
    if (shapes.length>2 && (!geometry || chordBlockers(geometry,shapes.indexOf(receiver),shapes.indexOf(source)).length)) return null;
    return skewAperture(receiver,source);
  }
  if (qdot(U, V).n) return null;
  const H = qdot(N, difference(src.center, dst.center));
  if (!H.n) return { coplanar: true };
  const receiverPlane = sheetForms(receiver).support,
    sourcePlane = sheetForms(source).support;
  const facing = qdot(qcross(dst.axisU, dst.axisV), difference(src.center, dst.center)).n > 0n ? 1 : -1;
  const coordinate = (axis, d) => divQ(qdot(axis, d), qdot(axis, axis));
  const frame = [U, V];
  const limits = (s, t) =>
    frame.map((axis) => {
      const c = coordinate(axis, difference(s.center, src.center));
      const w = addQ(absQ(coordinate(axis, s.axisU)), absQ(coordinate(axis, s.axisV)));
      return [mulQ(subQ(c, w), t), mulQ(addQ(c, w), t), subQ(exact(0), t)];
    });
  const boxes = [limits(src, exact(1))];
  const sign = H.n > 0n ? 1 : -1;
  for (const b of shapes) {
    if (b === receiver || b === source) continue;
    const support = supportForm(b);
    const [a, z] = planeExtrema(support, receiverPlane),
      [c, d] = planeExtrema(support, sourcePlane);
    if ((facing > 0 ? z <= 0 : a >= 0) || (sign > 0 ? c >= 0 : d <= 0)) continue;
    if (
      b.axes ||
      !aligned(support) ||
      ![support.axisU, support.axisV].every((v) => parallel(v, U) || parallel(v, V))
    )
      return null;
    const gap = qdot(N, difference(support.center, dst.center));
    boxes.push(limits(support, divQ(H, gap)));
  }
  const height2 = divQ(mulQ(H, H), qdot(N, N));
  transferIntegral();
  return {
    ...rectangleExpression(boxes, frame, src.center, limits(dst, exact(1)), height2),
    receivingSide: facing > 0 ? 0 : 1,
    height2,
    kind: 'rectangular-aperture',
  };
}
// Certify each oriented trace before considering publication. A convex outer
// side with an empty receiving hemisphere has only its supplied term.
function componentTraces(pose, lampOn, incidence, emission, topology) {
  const { shapes } = pose;
  const isolatedConvex = lampOn && shapes.every(s=>!s.axes && !nonzero(s) && s.color.every(c=>c<1)) &&
    Array.from({length: topology.components},(_,i)=>i).some(id=>id!==topology.exterior && !topology.lampDomains.includes(id) &&
      topology.traces.every(row=>row.length && row.every(t=>t.front===id || t.back===id)) &&
      convexEnclosure(topology,incidence,[...shapes.keys()],id));
  const regions = shapes.map((s, i) => {
    if (!s.axes) return ['front', 'back'].map((side) => [...new Set(topology.traces[i].map((t) => t[side]))]);
    return [topology.solidDomains(i)];
  });
  const members = Array.from({ length: topology.components }, () => new Set());
  regions.forEach((s, i) => s.flat().forEach((id) => members[id].add(i)));
  const values = members.map((group, id) => {
    if (
      (lampOn && topology.lampDomains.includes(id)) ||
      ([...group].some((i) => shapes[i].color.some((v) => v >= 1)) &&
        !convexEnclosure(topology, incidence, group, id))
    )
      return null;
    return matchedRadiance(group, shapes, id === topology.exterior);
  });
  const support = opticalReachability(pose, incidence, topology, emission, values);
  let open = 0;
  const sides = regions.map((rs, i) =>
    rs.map((ids, side) => {
      const possible = topology.halfspaceOwners[i]?.[side];
      if (shapes[i].color.every((v) => v === 0) || possible?.length === 0) return { supplied: true };
      if (isolatedConvex) return {supplied:true};
      if (support.wholeDark[i][side] === 7) return darkTrace;
      if ((support.noReturn[i][side] | support.wholeDark[i][side]) === 7) return { supplied: true };
      if (
        ids.length &&
        values[ids[0]] &&
        ids.every((id) =>
          values[id]?.every((v, k) => v.n === values[ids[0]][k].n && v.d === values[ids[0]][k].d),
        )
      )
        return { constant: values[ids[0]].map(roundedNumber), exactConstant: values[ids[0]] };
      open++;
      return null;
    }),
  );
  if (open)
    return {
      ...unavailable('The coupled settled field for this scene is unresolved.'),
      unresolvedSides: open,
      support: freeze(support),
      settledComponents: values.flatMap((v, i) => (v ? [i] : [])),
    };
  return { sides };
}
// Half the narrowest output-code spacing, in physical linear radiance units.
export const defaultRadianceError = 0.5 / (255 * 12.92);

export function createSettledCompiler() {
  const geometry = {};
  return (input) => prepareSettledField(input, geometry);
}

export function prepareSettledField(input, geometry) {
  lightWork.sceneCompilations++;
  const {
    shapes,
    lampRGB,
    lightPosition: lamp,
  } = structuredClone({
    shapes: input.shapes,
    lampRGB: input.lampRGB,
    lightPosition: input.lightPosition,
  });
  const pose = { shapes, lampRGB, lightPosition: lamp };
  if (lamp.length !== 3 || !lamp.every(Number.isFinite)) throw RangeError('Invalid lamp position');
  if (lampRGB.length !== 3 || !lampRGB.every((v) => Number.isFinite(v) && v >= 0))
    throw RangeError('Invalid lamp intensity');
  for (const s of shapes) {
    if (s.color.length !== 3 || !s.color.every((v) => Number.isFinite(v) && v >= 0 && v <= 1))
      throw RangeError('Invalid diffuse reflectance');
    if (s.emission) validateEmission(s.emission);
  }
  const emission = shapes.map(emissionExpression);
  if (emission.some((law) => !law))
    return unavailable('Nonnegative spatial emission on the authored surface is unresolved.');
  const lampOn = lampRGB.some((x) => x > 0),
    sources = shapes.filter(nonzero);
  const reflective = shapes.map((s, i) => (s.color.some((v) => v > 0) ? i : -1)).filter((i) => i >= 0);
  const incidence = compileIncidence(shapes);
  if (lampOn && reflective.length && incidence.some((g) => materialSide(g, lamp) === 0))
    return unavailable('A point lamp on a material boundary requires a singular source law.');
  const budget = input.maxRadianceError ?? defaultRadianceError;
  if (!Number.isFinite(budget) || budget < 0) throw RangeError('Invalid absolute radiance budget');
  let sides, certificate, feedbackAccounted = false;
  const dark = !lampOn && !sources.length && shapes.every((s) => s.color.every((v) => v < 1));
  if (dark) {
    sides = shapes.map((s) => Array(s.axes ? 1 : 2).fill(darkTrace));
  } else if (incidence.some((a, i) => incidence.slice(i + 1).some((b) => overlappingSheets(a, b)))) {
    return unavailable('The optical boundary on overlapping sheet interiors is unresolved.');
  } else if (
    reflective.some((i, a) =>
      reflective
        .slice(a + 1)
        .some(
          (j) =>
            shapes[i].color.some((v, k) => v > 0 && shapes[j].color[k] > 0) && !zeroExchange(incidence, i, j),
        ),
    )
  ) {
    let solution=budget && sameConvexMaterials(pose,incidence,geometry)
      ? convexPanelRelationship(pose,incidence,emission,budget,geometry):null;
    if(!solution){
      const topology = opticalTopology(shapes,lamp);
      solution = componentTraces(pose, lampOn, incidence, emission,topology);
      if (!solution.sides && budget > 0) {
        const pair = parallelRelationship(shapes, finiteEmitter, geometry);
        if (pair) solution = settleParallelRelationship(pair, pose, emission, exact(budget)) ?? solution;
        else solution = horizonRelationship(pose, incidence, emission, exact(budget), geometry) ??
          convexPanelRelationship(pose,incidence,emission,budget,geometry,topology) ?? solution;
      }
    }
    if (!solution.sides) return solution;
    sides = solution.sides;
    certificate = solution.certificate;
    feedbackAccounted = solution.feedbackAccounted;
  } else {
    sides = shapes.map((s) => Array(s.axes ? 1 : 2).fill({ supplied: true }));
    for (const i of reflective) {
      const receiver = shapes[i],
        laws = [];
      for (const source of sources) {
        if (
          !source.emission.some((t) => t.rgb.some((v, k) => v !== 0 && receiver.color[k] > 0)) ||
          zeroExchange(incidence, i, shapes.indexOf(source))
        )
          continue;
        const supplied = emission[shapes.indexOf(source)].exactConstant;
        if (!supplied) return unavailable('Transfer of spatial emission for these surfaces is unresolved.');
        const law = source.axes
          ? sphereExpression(receiver, source, shapes)
          : finiteEmitter(receiver, source, shapes, incidence);
        const visible = law ? (law.coplanar ? [] : [law]) :
          horizonApertures(shapes, incidence, i, shapes.indexOf(source));
        if (!visible) return unavailable('The visible finite-emitter field for these surfaces is unresolved.');
        const gainRGB = supplied.map((v, k) => mulQ(v, exact(receiver.color[k])));
        for (const term of visible)
          laws.push({ ...term, gainRGB, coefficientRanges: gainRGB.map(range.interval) });
      }
      sides[i] = Array(receiver.axes ? 1 : 2).fill({ supplied: true, laws });
    }
  }
  if (!certificate && lampOn) sides = directSheetDisplay(pose, incidence, emission, sides);
  if (!feedbackAccounted) equilibriumSolve();
  const field = freeze({
    published: true,
    ...(certificate ? { certificate } : {}),
    emission,
    pose,
    sides,
    incidence,
    normals: incidence.map((g) => g.sheet?.support.slice(0, 3).map((n) => ({ n, d: 1n })) ?? null),
    shadows: lampOn && reflective.length ? bindIncidence(incidence, lamp) : null,
  });
  publications.add(field);
  return field;
}

// Projection and the downstream differential kernel read the same trace.
export function settledRadiance(field, i, p, n, side, extension, quantize, kernel) {
  assertPublished(field);
  side ??= field.normals[i] && qdot(n.map(exact), field.normals[i]).n < 0n ? 1 : 0;
  const trace = field.sides[i][side],
    real = extension ?? rationalField;
  const base = trace.exactConstant
    ? trace.exactConstant.map(real.from)
    : emissionAt(field.emission[i], p, real);
  const shape = field.pose.shapes[i];
  const lamp =
    !trace.constant &&
    field.shadows &&
    shape.color.some((x) => x > 0) &&
    !obstructed(field.shadows, p, i, extension)
      ? squaredLamp(
          p,
          n,
          field.incidence[i].sheet?.support.slice(0, 3),
          field.pose.lightPosition,
          shape.color,
          field.pose.lampRGB,
          real,
        )
      : null;
  const laws = (trace.laws ?? []).filter((l) => l.kind === 'spherical-cap' || l.receivingSide === side);
  // A coarse scalar precision can finish a display query only if the entire
  // physical sum rounds to the same output code at both ends.
  if (quantize && !kernel && real === rationalField && (laws.length || trace.panelGroups) && laws.every((l) => ['rectangular-aperture','polygon-aperture'].includes(l.kind))) {
    const bounds = base.map(range.interval);
    if (lamp) for (let k = 0; k < 3; k++) bounds[k] = range.add(bounds[k], range.sqrt(range.interval(lamp[k])));
    for (const law of laws) {
      const gain = law.kind === 'polygon-aperture' ? polygonRange(law,p.map(range.interval)) : rectangleRange(law,p);
      for (let k = 0; k < 3; k++) bounds[k] = range.add(bounds[k], range.mul(gain, law.coefficientRanges[k]));
    }
    if(trace.panelGroups){
      const indirect=panelRange(trace.panelGroups,p.map(range.interval),field.pose.lampRGB);
      if(indirect)for(let k=0;k<3;k++)bounds[k]=range.add(bounds[k],indirect[k]);
      else bounds.fill([NaN,NaN]);
    }
    const codes = bounds.map(([lo, hi]) => {
      if (!Number.isFinite(lo) || !Number.isFinite(hi) || hi < 0) return null;
      const code = quantize(Math.max(0, lo));
      return code === quantize(hi) ? code : null;
    });
    if (codes.every((x) => x !== null)) return codes;
  }
  const terms = laws
    .map((l) => ({ c: l.gainRGB, f: l.kind === 'spherical-cap' ? sphereGain(l, p, n) : l.kind === 'polygon-aperture' ? polygonGain(l,p) : rectangleGain(l, p) }))
    .filter((t) => t.f);
  const panel=trace.panelGroups && panelExpression(trace.panelGroups,p,real);
  const rgb = base.map((x, k) => {
    const direct = lamp && real.sign(lamp[k]) > 0,
      finite = terms.filter((t) => t.c[k].n);
    if (!kernel && !finite.length && !panel) {
      if (!direct) return real.round(x);
      if (!real.sign(x)) return real.root(lamp[k]);
    }
    if (!direct && !finite.length && !panel && !real.sign(x)) return 0;
    return roundedPositive((ctx) => {
      let sum = real.enclose(x, ctx);
      if (direct) {
        const d = real.enclose(lamp[k], ctx);
        if (d[0] < 0n) return null;
        sum = ctx.add(sum, ctx.sqrt(d));
      }
      for (const t of finite) {
        const gain = t.f(ctx);
        if (!gain) return null;
        sum = ctx.add(sum, ctx.times(ctx.from(t.c[k]), gain));
      }
      if(panel){
        const v=panel(ctx,k,field.pose.lampRGB[k]);
        if(!v)return null;
        sum=ctx.add(sum,v);
      }
      if (!kernel) return sum;
      const scale = kernel(ctx);
      return scale && ctx.times(sum, scale);
    });
  });
  return quantize ? rgb.map(quantize) : rgb;
}

// The optical density uses exactly the same outgoing trace and rounds its
// product with the reciprocal geometric kernel only after scalar evaluation.
export function settledTransferDensity(field, receiver, source) {
  assertPublished(field);
  const common = commonField(receiver.extension, source.extension);
  const kernel = kernelExpression(
    field.incidence,
    receiver.owner,
    receiver.p.map(common.left),
    receiver.n.map(common.left),
    source.owner,
    source.p.map(common.right),
    source.n.map(common.right),
    common.field,
  );
  if (!kernel) return [0, 0, 0];
  return settledRadiance(
    field,
    source.owner,
    source.p,
    source.n,
    source.side,
    source.extension,
    undefined,
    kernel,
  );
}
