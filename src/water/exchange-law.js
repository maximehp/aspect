// Geometry-independent integral of the candidate's central pair interaction.
// This module evaluates a term of the proposed transition. The feature
// prototype in material.js does not call it. Integrals are over volume.
import { cross, dot, plus, scale, sub, submerged } from './geometry.js';

import { uncovered, visiblePieces } from './exchange-domain.js';

const zero = () => [0, 0, 0];
const matrix = fn => [0, 1, 2].map(i => [0, 1, 2].map(j => fn(i,j)));
const product = (m,v) => m.map(row => dot(row,v));
const trace = m => m[0][0] + m[1][1] + m[2][2];

export function pairStrength(density,radius,relaxationTime) {
  if(relaxationTime===Infinity) return 0;
  const strength=15*density/(4*Math.PI*relaxationTime*radius**5);
  if(!(strength>0 && Number.isFinite(strength))) throw RangeError('Interaction strength is outside the available range.');
  return strength;
}

// secondMoment is the integral of r r^T about center, without division by
// volume. With u(y) = velocity + spin × r, the cubic r·(spin × r) vanishes.
export function rigidMoments({ volume, center, secondMoment, bounds }, velocity, spin = zero()) {
  return { volume, center, bounds, secondMoment, momentum: scale(velocity,volume),
    positionVelocity: secondMoment.map(row => cross(spin,row)),
    weightedVelocity: product(secondMoment,velocity) };
}

// A source may also supply these same three velocity integrals directly
// for any nonrigid field. Joining sources translates their moments once.
export function joinMoments(parts) {
  if (!parts.length) throw RangeError('A grouped interaction needs occupied support.');
  const volume = parts.reduce((v,p) => v+p.volume,0);
  if (!(volume > 0 && Number.isFinite(volume))) throw RangeError('Expected positive finite volume.');
  // Accumulate relative to a local reference when the world origin is distant.
  const o = parts[0].center;
  const center = plus(o,parts.reduce((s,p) => plus(s,sub(p.center,o),p.volume),zero()),1/volume);
  const secondMoment = matrix(() => 0), positionVelocity = matrix(() => 0);
  let momentum = zero(), weightedVelocity = zero();
  for (const p of parts) {
    const d = sub(p.center,center);
    momentum = plus(momentum,p.momentum);
    weightedVelocity = plus(plus(plus(weightedVelocity,p.weightedVelocity),product(p.positionVelocity,d)),
      d,trace(p.positionVelocity)+dot(d,p.momentum));
    for (let i=0; i<3; i++) for (let j=0; j<3; j++) {
      secondMoment[i][j] += p.secondMoment[i][j] + p.volume*d[i]*d[j];
      positionVelocity[i][j] += p.positionVelocity[i][j] + d[i]*p.momentum[j];
    }
  }
  const bounds = { min: [0,1,2].map(i => Math.min(...parts.map(p => p.bounds.min[i]))),
    max: [0,1,2].map(i => Math.max(...parts.map(p => p.bounds.max[i]))) };
  return { volume, center, bounds, secondMoment, momentum, positionVelocity, weightedVelocity };
}

// Integral of r [r·(sourceVelocity - receivingVelocity)] with r = y - x.
// Material coefficient and time integration belong to the enclosing law.
export function integratedExchange(source, point, velocity) {
  const { volume, center, secondMoment, momentum, positionVelocity, weightedVelocity } = source;
  const d = sub(center,point);
  const incoming = plus(plus(weightedVelocity,product(positionVelocity,d)),d,
    trace(positionVelocity)+dot(d,momentum));
  return sub(incoming,plus(product(secondMoment,velocity),d,volume*dot(d,velocity)));
}

function boxUnion(a,b) {
  return { min: a.min.map((lo,i) => Math.min(lo,b.min[i])), max: a.max.map((hi,i) => Math.max(hi,b.max[i])) };
}

function faceBounds(face) {
  return { min: [0,1,2].map(i => Math.min(...face.points.map(p => p[i]))),
    max: [0,1,2].map(i => Math.max(...face.points.map(p => p[i]))) };
}

function overlap(a,b) {
  return a.min.every((v,i) => v <= b.max[i] && b.min[i] <= a.max[i]);
}

export function radialSupport(a,b,radius) {
  const nearest = a.min.map((lo,i) => Math.max(0,lo-b.max[i],b.min[i]-a.max[i]));
  const farthest = a.min.map((lo,i) => Math.max(Math.abs(lo-b.max[i]),Math.abs(a.max[i]-b.min[i])));
  const margin = 16*Number.EPSILON*Math.max(radius,...farthest);
  if (Math.hypot(...nearest)>radius+margin) return 'empty';
  return Math.hypot(...farthest)<radius-margin ? 'full' : 'partial';
}

// occupied contains convex spatial supports with min, max and hull planes.
// barriers are finite impermeable faces between the endpoints. Geometry is
// evaluated in binary64. Ambiguous radial bounds request a narrower domain.
export function compileExchange(source, receiverBounds, { radius, occupied, barriers = [] }) {
  if (!(radius>0 && Number.isFinite(radius))) throw RangeError('Expected a positive finite interaction radius.');
  const radial = radialSupport(source.bounds,receiverBounds,radius);
  if (radial === 'empty') return { support:'empty', at:zero };
  if (radial === 'partial') return { support:'unresolved', reason:'radius cuts the bounds' };
  const swept = boxUnion(source.bounds,receiverBounds);
  if (!occupied?.length || uncovered(swept,occupied).length) return { support:'unresolved', reason:'possible gap in occupied support' };
  if (barriers.some(face => overlap(swept,faceBounds(face)))) return { support:'unresolved', reason:'possible occlusion' };
  return { support:'full', at:(point,velocity) => integratedExchange(source,point,velocity) };
}

// Point fallback for arbitrary planar gaps and intervening faces inside the
// radius. All surviving fragments still enter exactly the same exchange term.
export function exchangeAtPoint(sourceShape, sourceVelocity, spin, point, receiverVelocity, options) {
  const { radius, occupied, barriers = [] } = options;
  if (!(radius>0 && Number.isFinite(radius))) throw RangeError('Expected a positive finite interaction radius.');
  const receiver = { min:point, max:point }, radial = radialSupport(sourceShape,receiver,radius);
  if (radial === 'empty') return { support:'empty', value:zero() };
  if (radial === 'partial') return { support:'unresolved', reason:'sphere cuts the source' };
  if (!occupied?.length) return { support:'unresolved', reason:'occupied geometry required' };
  const swept = boxUnion(sourceShape,receiver);
  const voids = uncovered(swept,occupied);
  const activeFaces = barriers.filter(face => overlap(swept,faceBounds(face)));
  const fragments = visiblePieces(sourceShape.hull.map(f => f.points),point,voids,activeFaces);
  let value = zero();
  for (const poly of fragments) {
    const props = submerged(poly,sourceShape.max[1],sourceShape.middle,[0,0],true);
    if (!props.volume) continue;
    const offset = sub(props.center,sourceShape.middle);
    const secondMoment = matrix((i,j) => props.second[3*i+j]-props.volume*offset[i]*offset[j]);
    const velocity = plus(sourceVelocity,cross(spin,sub(props.center,sourceShape.center)));
    const record = rigidMoments({ ...props, secondMoment, bounds:sourceShape },velocity,spin);
    value = plus(value,integratedExchange(record,point,receiverVelocity));
  }
  return { support:fragments.length ? 'integrated' : 'empty', value };
}
