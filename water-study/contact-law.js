// SI units. All fields describe continuous bodies. Display samples never enter this module.
const pi = Math.PI;
export const sheet = Object.freeze({ depth: 0.064, density: 1000, reach: 0.036, spring: 7600, traction: 145 });
const mass = sheet.density * sheet.depth / 2;
const targetLimit = [-0.012, 0.083];
export function attraction(h) {
  return sheet.traction * Math.max(0, 1 - h / sheet.reach);
}
export function cohesiveEnergy(h) {
  const remaining = Math.max(0, sheet.reach - h);
  return sheet.traction * (sheet.reach ** 2 - remaining ** 2) / (2 * sheet.reach);
}

export class SheetPair {
  constructor() {
    this.h = 0.030;
    this.target = this.h + attraction(this.h) / sheet.spring;
    this.v = 0;
    this.shearSpeed = 0;
    this.shearTravel = 0;
    this.time = 0;
    this.impactLoss = 0;
    this.impactImpulse = 0;
    this.appliedWork = 0;
    this.initialEnergy = this.energy();
  }
  energy() {
    return mass * (this.v ** 2 / 2 + this.shearSpeed ** 2) + cohesiveEnergy(this.h) + sheet.spring * (this.h - this.target) ** 2 / 2;
  }
  stir() {
    const before = this.energy();
    this.shearSpeed = Math.min(0.060, this.shearSpeed + 0.020);
    this.appliedWork += this.energy() - before;
  }
  pull(target) {
    const before = this.energy();
    this.target = Math.max(targetLimit[0], Math.min(targetLimit[1], target));
    this.appliedWork += this.energy() - before;
  }
  tap() {
    if (this.h === 0) return;
    const before = this.energy();
    this.v -= 0.065;
    this.appliedWork += this.energy() - before;
  }
  reaction() {
    return this.h === 0 && this.v === 0 ? Math.max(0, attraction(0) - sheet.spring * this.target) : 0;
  }
  advance(dt) {
    if (!Number.isFinite(dt) || dt < 0) throw new RangeError('Invalid elapsed time');
    this.time += dt;
    this.shearTravel += this.shearSpeed * dt;
    const reach = sheet.reach;
    while (dt > 0) {
      const freeForce = sheet.spring * (this.target - this.h) - attraction(this.h);
      if (this.h === 0 && this.v === 0 && freeForce <= 0) return;
      const inside = this.h < reach || (this.h === reach && (this.v < 0 || (this.v === 0 && freeForce < 0)));
      const stiffness = sheet.spring - (inside ? sheet.traction / reach : 0);
      const equilibrium = (sheet.spring * this.target - (inside ? sheet.traction : 0)) / stiffness;
      const omega = Math.sqrt(stiffness / mass);
      const offset = this.h - equilibrium;
      const sine = this.v / omega;
      const amplitude = Math.hypot(offset, sine);
      if (amplitude === 0) return;
      // h = equilibrium + amplitude*cos(omega*t-phase). Select the outgoing crossing.
      const phase = Math.atan2(sine, offset);
      let next = dt, boundary = null;
      const crossing = (level, direction) => {
        const ratio = (level - equilibrium) / amplitude;
        // Returning to a turning point after traversing both branches can put
        // the ratio a few ulps inside the interval and invent a second impact.
        if (Math.abs(ratio) >= 1 - 48 * Number.EPSILON) return;
        let angle = phase - direction * Math.acos(ratio);
        angle = (angle % (2*pi) + 2*pi) % (2*pi);
        if (level === this.h && Math.sign(this.v) === direction && angle < 1e-11) angle = 2*pi;
        const t = angle / omega;
        if (t <= next) { next = t; boundary = level; }
      };
      if (inside) { crossing(0, -1); crossing(reach, 1); }
      else crossing(reach, -1);
      const c = Math.cos(omega * next), s = Math.sin(omega * next);
      this.h = boundary ?? Math.max(0, equilibrium + offset * c + sine * s);
      this.v = this.v * c - omega * offset * s;
      dt -= next;
      if (boundary === 0) {
        this.impactLoss += mass * this.v ** 2 / 2;
        this.impactImpulse += mass * Math.abs(this.v);
        this.v = 0;
      }
    }
  }
}

export const aperture = 0.047;
const edgeGap = 0.014;
const means = { 2: 2/3, 4: 8/15, 6: 16/35 };
const mobility = 2/1000;
export function impact(t, power, speed) {
  const b = edgeGap / aperture ** power, mean = means[power];
  const h = speed * t;
  const a = h > 0 ? (h / (b * mean)) ** (1 / power) : 0;
  const impulse = 4 * speed * a ** 3 / (3 * mobility);
  return {
    a, impulse, force: t > 0 ? (3/power)*impulse/t : (t === 0 && power > 3 ? Infinity : 0),
    gap(r) {
      if (h <= 0) return b * r ** power - h;
      if (r <= a) return 0;
      const u = a/r, theta = Math.asin(u), c = Math.sqrt(1-u*u);
      let integral = theta;
      for (let n=2; n<=power; n+=2) integral = ((n-1)*integral - u**(n-1)*c)/n;
      return Math.max(0, b*r**power - h + (2/pi)*(h*theta - mean*b*(power+1)*r**power*integral));
    },
    pressure(r) {
      if (a === 0 || r >= a) return 0;
      const da = a / (power*t);
      return 2*speed*a*da / (pi*mobility*Math.sqrt(a*a-r*r));
    }
  };
}
export function opening(t, loadRate) {
  const b = 6800;
  const alpha = loadRate / (2*b);
  const a = Math.sqrt(alpha*t);
  const gapScale = 32*mobility*b*Math.sqrt(alpha)/(15*pi);
  return {
    a, volume: 64*mobility*b*alpha**1.5*t**3.5/105,
    gap(r) { return gapScale*Math.max(0,t-r*r/alpha)**2.5; },
    pressure(r) {
      if (r <= a) return 0;
      // Riesz potential of sqrt(a^2-r^2) outside the disk, by radial integration.
      const ratio = a/r, root = Math.sqrt(Math.max(0,1-ratio*ratio));
      const correction = (2*b/pi)*((2*a*a-r*r)*Math.asin(ratio) + r*r*ratio*root);
      return Math.max(0, b*r*r - loadRate*t + correction);
    }
  };
}
