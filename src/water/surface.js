// One current-pose height function and its derivatives for contact, receivers
// and the eventual image. No temporal or spatial sampling grid is stored.
import { cross, dot, length, normalise, plus, riseAt, scale, sub } from './geometry.js';

export function oscillator(mode, time) {
  const angle = mode.frequency * (time - mode.time), c = Math.cos(angle), s = Math.sin(angle);
  return [mode.height * c + mode.speed / mode.frequency * s,
    mode.speed * c - mode.height * mode.frequency * s];
}

export function verticalRatio(k, h, y, odd) {
  if (!(h > 0)) return 0;
  y = Math.min(h, Math.max(0, y));
  const envelope = Math.exp(k * (y - h));
  return odd ? envelope * Math.expm1(-2 * k * y) / Math.expm1(-2 * k * h)
    : envelope * (1 + Math.exp(-2 * k * y)) / (1 + Math.exp(-2 * k * h));
}

export function surfaceField(b, time) {
  const frame = b.frame, slope = [...b.slope], middle = [...b.shape.middle], level = b.level;
  const modes = frame ? [...b.waves.values()].map(mode => {
    const [height, speed] = oscillator(mode, time);
    return { ...mode, height, speed };
  }) : [];
  const amplitude = modes.reduce((s, m) => s + Math.abs(m.height), 0);
  const curvatureBound = modes.reduce((s, m) => s + Math.abs(m.height) * m.k * m.k, 0);
  const gradientBound = length(slope) + modes.reduce((s, m) => s + Math.abs(m.height) * m.k, 0);
  function at(x, z) {
    const p = [x, level, z], gradient = [...slope], curvature = [0, 0, 0];
    let height = level + riseAt(slope, middle, p);
    if (modes.length) {
      const d = sub(p, frame.origin), u = dot(frame.u, d), v = dot(frame.v, d);
      for (const { kx, kz, height: q } of modes) {
        const cu = Math.cos(kx*u), su = Math.sin(kx*u), cv = Math.cos(kz*v), sv = Math.sin(kz*v);
        const basis = cu*cv, du = -kx*su*cv, dv = -kz*cu*sv;
        height += q*basis;
        for (const [j, i] of [[0, 0], [1, 2]]) gradient[j] += q*(du*frame.u[i] + dv*frame.v[i]);
        for (const [j, a, c] of [[0, 0, 0], [1, 0, 2], [2, 2, 2]])
          curvature[j] += q*(-basis*(kx*kx*frame.u[a]*frame.u[c] + kz*kz*frame.v[a]*frame.v[c]) +
            kx*kz*su*sv*(frame.u[a]*frame.v[c] + frame.v[a]*frame.u[c]));
      }
    }
    return { height, gradient, curvature, normal: normalise([-gradient[0], 1, -gradient[1]]) };
  }
  return { frame, modes, level, middle, slope, amplitude, gradientBound, curvatureBound, at };
}

export const sinc = x => x === 0 ? 1 : Math.sin(x)/x;
const sincPrime = x => Math.abs(x) < .001 ? x*(-1/3 + x*x/30) : (x*Math.cos(x) - Math.sin(x))/(x*x);

// The pressure integral and its lever arm on a horizontal submerged rectangle.
// A short wave spanning many periods can vanish from the net lift while its
// curvature remains in the optical query. Coordinates along the patch are free.
export function rectangularPressure(face, field, tolerance) {
  const p = face.points, f = field.frame;
  if (!f || p.length !== 4 || p.some(q => Math.abs(q[1] - p[0][1]) > tolerance)) return null;
  const e = scale(sub(p[1], p[0]), .5), g = scale(sub(p[3], p[0]), .5), c = plus(plus(p[0], e), g);
  if (length(sub(plus(plus(c,e),g), p[2])) > tolerance) return null;
  const base = q => field.level + riseAt(field.slope, field.middle, q) - q[1];
  if (Math.min(...p.map(base)) < field.amplitude) return null;
  let mean = base(c);
  let momentE = (field.slope[0]*e[0] + field.slope[1]*e[2])/3;
  let momentG = (field.slope[0]*g[0] + field.slope[1]*g[2])/3;
  const r = sub(c, f.origin);
  for (const m of field.modes) {
    const q = .5*m.height*verticalRatio(m.k, field.level-f.bottom, c[1]-f.bottom, false);
    for (const sign of [-1, 1]) {
      const k = plus(scale(f.u, m.kx), f.v, sign*m.kz);
      const ke = dot(k,e), kg = dot(k,g), phase = dot(k,r);
      const se = sinc(ke), sg = sinc(kg);
      mean += q*Math.cos(phase)*se*sg;
      momentE += q*Math.sin(phase)*sincPrime(ke)*sg;
      momentG += q*Math.sin(phase)*se*sincPrime(kg);
    }
  }
  const area = 4*length(cross(e,g));
  return { area, center: c, integral: area*Math.max(0,mean),
    pressureCenter: mean > 0 ? plus(plus(c,e,momentE/mean),g,momentG/mean) : c };
}

// Along a ballistic path, the bound on the second derivative separates
// monotone intervals and rejects intervals whose height gap cannot reach zero.
export function surfaceCrossings(field, arc, lo, hi, tolerance) {
  const pos = t => plus(plus(arc.origin, arc.velocity, t), arc.acceleration, .5*t*t);
  const vel = t => plus(arc.velocity, arc.acceleration, t);
  const gap = t => {
    const p = pos(t), v = vel(t), s = field.at(p[0],p[2]);
    return { value: p[1] - s.height, derivative: v[1] - s.gradient[0]*v[0] - s.gradient[1]*v[2] };
  };
  const flatSpeed = v => Math.hypot(v[0],v[2]);
  const maxSpeed = Math.max(flatSpeed(vel(lo)),flatSpeed(vel(hi)));
  const bound = Math.abs(arc.acceleration[1]) + field.gradientBound*flatSpeed(arc.acceleration) + field.curvatureBound*maxSpeed*maxSpeed;
  const hits = [], pending = [[lo, hi]];
  while (pending.length) {
    const [a,b] = pending.pop(), h = (b-a)/2, mid = a+h, sample = gap(mid);
    if (Math.abs(sample.value) > (Math.abs(sample.derivative) + .5*bound*h)*h + tolerance) continue;
    if (sample.derivative-bound*h >= 0) continue;
    if (sample.derivative+bound*h < 0 || mid === a || mid === b ||
        (Math.abs(sample.derivative) + bound*h)*h <= tolerance) {
      if (gap(a).value < 0 || gap(b).value >= 0) continue;
      let l = a, r = b;
      for (let j = 0; j < 48; j++) { const t = (l+r)/2; if (gap(t).value > 0) l=t; else r=t; }
      hits.push((l+r)/2);
    } else pending.push([mid,b], [a,mid]);
  }
  return hits;
}
