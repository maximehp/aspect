import { factorSystem } from '../water/section-linear.js';
import { tankPotentials } from './tank-potentials.js';

const vector = n => new Float64Array(n);
const dot = (a,b) => a.reduce((s,v,i) => s+v*b[i],0);
const apply = (rows,x) => Float64Array.from(rows,row => dot(row,x));
const transpose = rows => Array.from(rows[0], (_,i) => Float64Array.from(rows,row => row[i]));

// Symmetric Jacobi diagonalization. The cosine basis makes the gravitational
// stiffness a scalar multiple of the identity. Diagonalize once per geometry.
function oscillators(mass, stiffness) {
  const n = mass.length, a = mass.map(row => Float64Array.from(row));
  const axes = a.map((_,i) => Float64Array.from({length:n}, (_,j) => Number(i === j)));
  const tolerance = 32*Number.EPSILON*Math.max(...a.map((row,i) => Math.abs(row[i])));
  for (let sweep = 0; ; sweep++) {
    let largest = 0;
    for (let i = 0; i < n; i++) for (let j = i+1; j < n; j++) {
      const off = a[i][j];
      largest = Math.max(largest,Math.abs(off));
      if (Math.abs(off) <= tolerance) continue;
      const angle = 0.5*Math.atan2(2*off,a[j][j]-a[i][i]);
      const c = Math.cos(angle), s = Math.sin(angle), ii = a[i][i], jj = a[j][j];
      a[i][i] = c*c*ii - 2*s*c*off + s*s*jj;
      a[j][j] = s*s*ii + 2*s*c*off + c*c*jj;
      a[i][j] = a[j][i] = 0;
      for (let k = 0; k < n; k++) {
        if (k !== i && k !== j) {
          const ki = a[k][i], kj = a[k][j];
          a[k][i] = a[i][k] = c*ki-s*kj;
          a[k][j] = a[j][k] = s*ki+c*kj;
        }
        const vi = axes[i][k], vj = axes[j][k];
        axes[i][k] = c*vi-s*vj;
        axes[j][k] = s*vi+c*vj;
      }
    }
    if (largest <= tolerance) break;
    if (sweep >= 64) throw RangeError('Wave diagonalization did not converge.');
  }
  const masses = a.map((row,i) => row[i]);
  if (!masses.every(m => Number.isFinite(m) && m > 0)) throw RangeError('Unresolved tank inertia.');
  const frequencies = masses.map(m => Math.sqrt(stiffness/m));
  function advance(q,v,load,h) {
    const pos = vector(n), speed = vector(n);
    axes.forEach((axis,i) => {
      const omega = frequencies[i], angle = omega*h;
      const s = Math.sin(angle), oneMinusCos = 2*Math.sin(angle/2)**2;
      const x = dot(axis,q), u = dot(axis,v), offset = dot(axis,load)/stiffness-x;
      const endX = x + oneMinusCos*offset + s*u/omega;
      const endU = u + omega*s*offset - oneMinusCos*u;
      for (let k = 0; k < n; k++) {
        pos[k] += axis[k]*endX;
        speed[k] += axis[k]*endU;
      }
    });
    return [pos,speed];
  }
  return { advance, frequencies };
}

// Finite-time transition of the first-order material map about the reference
// polygon and flat surface. Generalized coordinates end in surge, heave, roll.
export function createBodyFlowMap(options) {
  const { modes, width, density = 1000, gravity = 9.81, bodyMass, inertia } = options;
  if (![gravity,bodyMass,inertia].every(v => Number.isFinite(v) && v > 0)) {
    throw RangeError('Expected positive gravity, body mass and moment of inertia.');
  }
  const boundary = tankPotentials({ ...options, density });
  const mass = boundary.mass, stiffness = density*gravity*width/2, dofs = modes+3;
  const surface = mass.slice(0,modes).map(row => row.slice(0,modes));
  const coupling = mass.slice(0,modes).map(row => row.slice(modes));
  const rigid = mass.slice(modes).map((row,i) => {
    const block = row.slice(modes);
    block[i] += [bodyMass,bodyMass,inertia][i];
    return block;
  });
  const solveRigid = factorSystem(rigid);
  const transfer = transpose(coupling.map(row => solveRigid(row)));
  const effective = surface.map((row,i) => row.map((v,j) =>
    v-coupling[i].reduce((s,c,k) => s+c*transfer[k][j],0)));
  const held = oscillators(surface,stiffness), free = oscillators(effective,stiffness);
  const noLoad = vector(modes);
  const initial = () => ({ time: 0, position: vector(dofs), velocity: vector(dofs) });

  // Null acceleration releases the body. A supplied vector prescribes its
  // acceleration for the interval. Both paths use the same kinetic form.
  function advance(state,h,acceleration = null) {
    if (!Number.isFinite(h) || h < 0 || !Number.isFinite(state.time+h) ||
        (acceleration !== null && (acceleration.length !== 3 || !acceleration.every(Number.isFinite)))) {
      throw RangeError('Invalid interval or rigid acceleration.');
    }
    if (h === 0) return { state, impulse: vector(3) };
    const q = state.position.subarray(0,modes), v = state.velocity.subarray(0,modes);
    const load = acceleration === null ? noLoad : apply(coupling,acceleration).map(x => -x);
    const system = acceleration === null ? free : held;
    const [endQ,endV] = system.advance(q,v,load,h);
    const position = vector(dofs), velocity = vector(dofs);
    position.set(endQ); velocity.set(endV);
    const dq = endQ.map((x,i) => x-q[i]-h*v[i]), dv = endV.map((x,i) => x-v[i]);
    for (let i = 0; i < 3; i++) {
      const j = modes+i;
      position[j] = state.position[j] + h*state.velocity[j] +
        (acceleration === null ? -dot(transfer[i],dq) : 0.5*h*h*acceleration[i]);
      velocity[j] = state.velocity[j] +
        (acceleration === null ? -dot(transfer[i],dv) : h*acceleration[i]);
    }
    const deltaV = velocity.map((x,i) => x-state.velocity[i]);
    const impulse = apply(mass.slice(modes),deltaV).map(x => -x);
    return { state: { time: state.time+h, position, velocity }, impulse };
  }

  function probe(x,y) {
    const { phi,vx,vy } = boundary.at(x,y);
    return {
      materialAt: state => [x+dot(vx,state.position),y+dot(vy,state.position)],
      velocityAt: state => [dot(vx,state.velocity),dot(vy,state.velocity)],
      potentialAt: state => dot(phi,state.velocity)
    };
  }
  function energy({position,velocity}) {
    const fluid = 0.5*(dot(velocity,apply(mass,velocity)) +
      stiffness*dot(position.subarray(0,modes),position.subarray(0,modes)));
    const [u,v,w] = velocity.subarray(modes);
    return { fluid, total: fluid + 0.5*(bodyMass*(u*u+v*v)+inertia*w*w) };
  }
  return { initial, advance, probe, energy, frequencies: [...held.frequencies],
    panelCount: boundary.panelCount, reciprocityError: boundary.reciprocityError };
}
