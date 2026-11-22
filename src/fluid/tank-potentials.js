import { factorSystem } from '../water/section-linear.js';

// Unit-thickness, 2D tank. Each basis potential has a specified outward
// normal derivative on the fluid boundary. Only the boundary is discretized.
const tau = 2 * Math.PI;

function signedArea(vertices) {
  return vertices.reduce((sum, [x, y], i) => {
    const [u, v] = vertices[(i + 1) % vertices.length];
    return sum + x * v - y * u;
  }, 0) / 2;
}

function checkOutline(vertices, width, depth) {
  if (vertices.length === 0) return; // Empty tank for a reference solution.
  if (vertices.length < 3 || vertices.some(([x, y]) =>
    !(x > 0 && x < width && y > -depth && y < 0))) throw RangeError('Expected a submerged polygon.');
  if (!signedArea(vertices)) throw RangeError('Degenerate polygon.');
  const cross = (a, b, c) => (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]);
  const onSegment = (a, b, c) => cross(a, b, c) === 0 &&
    (c[0]-a[0])*(c[0]-b[0]) + (c[1]-a[1])*(c[1]-b[1]) <= 0;
  const n = vertices.length;
  for (let i = 0; i < n; i++) {
    const a = vertices[i], b = vertices[(i+1)%n], prev = vertices[(i+n-1)%n];
    if ((a[0] === b[0] && a[1] === b[1]) || onSegment(prev, a, b) || onSegment(a, b, prev)) {
      throw RangeError('Degenerate polygon edge.');
    }
    for (let j = i+2; j < n; j++) {
      if (i === 0 && j === n-1) continue;
      const c = vertices[j], d = vertices[(j+1)%n];
      if ((cross(a,b,c)*cross(a,b,d) < 0 && cross(c,d,a)*cross(c,d,b) < 0) ||
          onSegment(a,b,c) || onSegment(a,b,d) || onSegment(c,d,a) || onSegment(c,d,b)) {
        throw RangeError('Polygon intersects itself.');
      }
    }
  }
}

// Closed-form integral of log(r)/(2 pi) on one segment and its gradient.
// Queries of the gradient belong strictly inside the reference fluid domain.
function kernel(panel, x, y, result) {
  const { ax, ay, tx, ty, nx, ny, length } = panel;
  const dx = x - ax, dy = y - ay;
  const u = dx*tx + dy*ty, v = dx*nx + dy*ny, w = u-length;
  const a = Math.log(Math.hypot(u,v)), b = Math.log(Math.hypot(w,v));
  const angle = Math.atan2(length*v, u*w + v*v);
  result[0] = ((u === 0 ? 0 : u*a) - (w === 0 ? 0 : w*b) - length + v*angle) / tau;
  result[1] = (tx*(a-b) + nx*angle) / tau;
  result[2] = (ty*(a-b) + ny*angle) / tau;
}

export function tankPotentials({ width, depth, polygon, center, panelSize, modes, density }) {
  if (![width, depth, panelSize, density].every(v => Number.isFinite(v) && v > 0) ||
      !Number.isInteger(modes) || modes < 1 || center.length !== 2 || !center.every(Number.isFinite)) {
    throw RangeError('Invalid tank dimensions, origin or surface order.');
  }
  checkOutline(polygon, width, depth);
  const panels = [];
  function edge(a, b, kind) {
    const dx = b[0]-a[0], dy = b[1]-a[1], side = Math.hypot(dx,dy);
    // Grade toward the vertices, where a single-layer density can be singular
    // even when the physical velocity is smooth. panelSize caps the longest panel.
    const count = Math.ceil(0.5*Math.PI*side/panelSize);
    const tx = dx/side, ty = dy/side;
    if (kind === 'surface' && count <= modes) throw RangeError('Surface order exceeds boundary resolution.');
    for (let i = 0; i < count; i++) {
      const start = Math.sin(0.5*Math.PI*i/count)**2;
      const end = Math.sin(0.5*Math.PI*(i+1)/count)**2;
      const length = side*(end-start), ax = a[0]+dx*start, ay = a[1]+dy*start;
      panels.push({ ax, ay, tx, ty, nx: ty, ny: -tx, length, kind,
        x: ax+tx*length/2, y: ay+ty*length/2 });
    }
  }
  const tank = [[0,-depth], [width,-depth], [width,0], [0,0]];
  tank.forEach((a,i) => edge(a,tank[(i+1)%4],i === 2 ? 'surface' : 'wall'));
  const hole = signedArea(polygon) > 0 ? [...polygon].reverse() : polygon;
  hole.forEach((a,i) => edge(a,hole[(i+1)%hole.length],'body'));
  const n = panels.length, dofs = modes+3;
  const normal = Array.from({ length: dofs }, () => new Float64Array(n));
  const solveRows = [], potential = [], value = new Float64Array(3);
  for (const [i,p] of panels.entries()) {
    const row = new Float64Array(n+1), trace = new Float64Array(n);
    row[n] = 1; // Compatibility correction, with zero total single-layer charge.
    for (let j = 0; j < n; j++) {
      kernel(panels[j],p.x,p.y,value);
      row[j] = i === j ? -0.5 : p.nx*value[1] + p.ny*value[2];
      trace[j] = value[0];
    }
    solveRows.push(row);
    potential.push(trace);
    if (p.kind === 'surface') {
      for (let k = 0; k < modes; k++) normal[k][i] = Math.cos((k+1)*Math.PI*p.x/width);
    } else if (p.kind === 'body') {
      normal[modes][i] = p.nx;
      normal[modes+1][i] = p.ny;
      normal[modes+2][i] = (p.x-center[0])*p.ny - (p.y-center[1])*p.nx;
    }
  }
  solveRows.push([...panels.map(p => p.length), 0]);
  const solve = factorSystem(solveRows);
  const densities = normal.map(rhs => solve([...rhs,0]).slice(0,n));
  const mass = Array.from({ length: dofs }, () => new Float64Array(dofs));
  for (const [j,sigma] of densities.entries()) for (const [i,p] of panels.entries()) {
    let phi = 0;
    for (let s = 0; s < n; s++) phi += potential[i][s]*sigma[s];
    for (let k = 0; k < dofs; k++) mass[k][j] += density*p.length*normal[k][i]*phi;
  }
  // Green's identity requires symmetry. Retain the pre-symmetrization error.
  let asymmetry = 0, scale = 0;
  for (let i = 0; i < dofs; i++) {
    scale = Math.max(scale, Math.abs(mass[i][i]));
    for (let j = 0; j < i; j++) {
      asymmetry = Math.max(asymmetry, Math.abs(mass[i][j]-mass[j][i]));
      mass[i][j] = mass[j][i] = (mass[i][j]+mass[j][i])/2;
    }
  }
  // The expression depends on the query location alone and can be reused.
  function at(x,y) {
    const phi = new Float64Array(dofs), vx = new Float64Array(dofs), vy = new Float64Array(dofs);
    for (const [s,p] of panels.entries()) {
      kernel(p,x,y,value);
      for (let k = 0; k < dofs; k++) {
        const weight = densities[k][s];
        phi[k] += weight*value[0];
        vx[k] += weight*value[1];
        vy[k] += weight*value[2];
      }
    }
    return { phi, vx, vy };
  }
  return { mass, at, panelCount: n, reciprocityError: asymmetry/scale };
}
