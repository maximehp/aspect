// Exact finite-time propagation of linear perturbations about a homogeneous
// Euler–Korteweg fluid in free space. Each real mode has a physical wavevector
// in radians per unit length. Density and velocity means are perturbations.
// Optional spatial acceleration stays fixed in the frame of the uniform boost.
import { capillaryEnergy } from './capillary-energy.js';

const axes = [0,1,2];
const zero = () => [0,0,0];
const dot = (a,b) => a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
const vector = v => Array.isArray(v) && v.length === 3 && v.every(Number.isFinite);

function propagator(frequency, unstable, time) {
  const phase = frequency*time;
  if (!Number.isFinite(phase)) throw RangeError('Wave phase exceeds finite arithmetic.');
  if (phase === 0) return (value, rate, source = 0) => value + time*rate + (source ? .5*(source*time)*time : 0);
  if (unstable && Math.abs(phase) > 1) {
    // Preserve a purely decaying eigenmode even when its growing companion
    // would overflow. Small nonzero growth may still give a finite result.
    const scaled = (x, s) => {
      if (x === 0) return 0;
      const e = Math.exp(s);
      return Number.isFinite(e) && e !== 0 ? e*x : Math.sign(x)*Math.exp(Math.log(Math.abs(x))+s);
    };
    return (value, rate, source = 0) => {
      const slope = rate/frequency;
      const offset = source ? (source/frequency)/frequency : 0;
      const shifted = value + offset;
      return scaled(.5*shifted + .5*slope, phase) + scaled(.5*shifted - .5*slope, -phase) - offset;
    };
  }
  const c = unstable ? Math.cosh(phase) : Math.cos(phase);
  const s = unstable ? Math.sinh(phase) : Math.sin(phase);
  const integral = Math.abs(phase) < 1 ? time * (s/phase) : s/frequency;
  const half = phase/2, sh = unstable ? Math.sinh(half) : Math.sin(half);
  const halfIntegral = Math.abs(phase) < 1 ? (time/2)*(half ? sh/half : 1) : sh/frequency;
  return (value, rate, source = 0) => c*value + integral*rate + (source ? 2*(source*halfIntegral)*halfIntegral : 0);
}

export function prepareCapillaryWaves({rho0, boost = zero(), density = {}, velocity = {}, acceleration = {}, ...material}) {
  const {A, kappa, halfJump, midpoint} = capillaryEnergy(material);
  if (!(rho0 > 0 && Number.isFinite(rho0)) || !vector(boost))
    throw RangeError('Supply positive background density and a finite uniform boost.');
  const stiffness = 4*A*(3*(rho0-midpoint)**2 - halfJump**2);
  if (!Number.isFinite(density.mean ?? 0) || !vector(velocity.mean ?? zero()) || !vector(acceleration.mean ?? zero()))
    throw RangeError('Supply finite scalar and vector means.');
  const flow = [...boost], mean = [rho0 + (density.mean ?? 0), ...(velocity.mean ?? zero()), ...(acceleration.mean ?? zero())];

  const waves = new Map();
  function addModes(field, offset) {
    if (!Array.isArray(field.modes ?? [])) throw RangeError('Expected an array of wave modes.');
    for (const mode of field.modes ?? []) {
      if (!mode || !vector(mode.k)) throw RangeError('Expected a finite physical wavevector.');
      const c = mode.cos ?? (offset ? zero() : 0), s = mode.sin ?? (offset ? zero() : 0);
      if (!(offset ? vector(c) && vector(s) : Number.isFinite(c) && Number.isFinite(s)))
        throw RangeError('Expected finite amplitudes of the field dimension.');
      const sign = mode.k.find(v => v !== 0) < 0 ? -1 : 1;
      const k = mode.k.map(v => sign*v), key = k.join(',');
      let wave = waves.get(key);
      if (!wave) {
        wave = {k, c:Array(7).fill(0), s:Array(7).fill(0)};
        waves.set(key, wave);
      }
      if (offset) for (const i of axes) { wave.c[offset+i] += c[i]; wave.s[offset+i] += sign*s[i]; }
      else { wave.c[0] += c; wave.s[0] += sign*s; }
    }
  }
  addModes(density, 0);
  addModes(velocity, 1);
  addModes(acceleration, 4);
  const traveling = [];
  for (const {k, c, s} of waves.values()) {
    if (!c.every(Number.isFinite) || !s.every(Number.isFinite)) throw RangeError('Wave amplitude overflow.');
    if (c.every(v => v === 0) && s.every(v => v === 0)) continue;
    const size = Math.hypot(...k);
    if (size === 0) {
      for (let i = 0; i < mean.length; i++) mean[i] += c[i];
      continue;
    }
    const dir = k.map(v => v/size), g = stiffness + kappa*size**2;
    const modulus = rho0*Math.abs(g);
    const speed = modulus > 0 && Number.isFinite(modulus) ? Math.sqrt(modulus) : Math.sqrt(rho0)*Math.sqrt(Math.abs(g));
    const frequency = size*speed;
    if (!Number.isFinite(frequency)) throw RangeError('Wave frequency overflow.');
    const uc = c.slice(1,4), us = s.slice(1,4), wc = dot(dir,uc), ws = dot(dir,us);
    const ac = c.slice(4), as = s.slice(4), fc = dot(dir,ac), fs = dot(dir,as);
    // In the translating frame ρ'' + ω²ρ = −ρ₀ div(a). Longitudinal
    // velocity has homogeneous second derivative dynamics and initial rate
    // shifted by a·dir. The transverse acceleration integrates directly.
    traveling.push({k, dir, frequency, unstable:g<0, rc:c[0], rs:s[0], wc, ws,
      rcRate:-rho0*size*ws, rsRate:rho0*size*wc, wcRate:-g*size*s[0]+fc, wsRate:g*size*c[0]+fs,
      rcSource:-rho0*size*fs, rsSource:rho0*size*fc,
      tc:uc.map((v,i) => v-dir[i]*wc), ts:us.map((v,i) => v-dir[i]*ws),
      ac:ac.map((v,i) => v-dir[i]*fc), as:as.map((v,i) => v-dir[i]*fs)});
  }
  function sample(point, time = 0) {
    if (!vector(point) || !Number.isFinite(time)) throw RangeError('Expected a finite position and time.');
    const q = point.map((v,i) => v-time*flow[i]), state = mean.slice(0,4);
    for (const i of axes) state[i+1] += time*mean[4+i];
    for (const w of traveling) {
      const phase = dot(w.k,q), c = Math.cos(phase), s = Math.sin(phase);
      const evolve = propagator(w.frequency,w.unstable,time);
      state[0] += evolve(w.rc,w.rcRate,w.rcSource)*c + evolve(w.rs,w.rsRate,w.rsSource)*s;
      const normal = evolve(w.wc,w.wcRate)*c + evolve(w.ws,w.wsRate)*s;
      for (const i of axes) state[i+1] += (w.tc[i]+time*w.ac[i])*c + (w.ts[i]+time*w.as[i])*s + w.dir[i]*normal;
    }
    const velocity = flow.map((v,i) => v+state[i+1]);
    if (!Number.isFinite(state[0]) || !vector(velocity)) throw RangeError('Wave output exceeds finite arithmetic.');
    return {density:state[0], velocity};
  }
  return {sample};
}
