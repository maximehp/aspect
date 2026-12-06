// Exterior geometric-optics radiance on an isolated homogeneous sphere.
// A backwards exterior ray (p,d) carries the conserved moment (p-center)×d.
// Each declared input channel is exactly c(moment) + g(moment)·d. No fit.
import { halfMomentAperture } from './meridian-aperture.js';
import { interval, pi, mul } from '../elementary-interval.js';
import { cross, dot, sub, unit } from '../cpu-geometry.js';

const length = (v) => Math.hypot(...v);
const finite3 = (v) => v?.length === 3 && v.every(Number.isFinite);
const zero = [0, 0, 0];
const sources = new WeakSet();

function declare(source) {
  sources.add(source);
  return Object.freeze(source);
}

// Oriented cap rim, gate meridian and receiver horizon. Intersect each
// physical circle with the other physical half-spaces in its own angle.
function horizonCutArea(axis, sin, cos, gate, normal) {
  const tau = 2*Math.PI;
  const cuts = [normal];
  if (gate) {
    const parallel = length(cross(normal,gate));
    if (parallel === 0 && dot(normal,gate) < 0) return 0;
    if (parallel !== 0) cuts.push(gate);
  }
  const u = unit(cross(axis, Math.abs(axis[0])<0.8 ? [1,0,0] : [0,1,0]));
  const v = cross(axis,u), n = [dot(normal,u),dot(normal,v),dot(normal,axis)];
  let area = 0;
  // Translate the vector-area integral to the cap center. A circular
  // arc is one chord triangle and one circular segment. With a distant
  // sphere this avoids cancellation of O(sin θ) terms in an O(sin³ θ) flux.
  function arc(delta, radius, pole, a, b) {
    if (!(delta>0)) return;
    const local = (p) => [dot(p,u),dot(p,v),-dot(p,p)/2];
    const x = delta*delta;
    const segment = delta<0.02 ?
      delta*x*(1/6+x*(-1/120+x*(1/5040-x/362880))) : delta-Math.sin(delta);
    area += (dot(n,cross(local(a),local(b)))+radius*radius*dot(normal,pole)*segment)/2;
  }
  let rim = [[0,tau]];
  for (const cut of cuts) {
    const x = sin*dot(cut,u), y = sin*dot(cut,v);
    const level = -cos*dot(cut,axis), amplitude = Math.hypot(x,y);
    if (level <= -amplitude) continue;
    if (level >= amplitude) { rim = []; break; }
    const mid = Math.atan2(y,x), width = Math.atan2(Math.sqrt((amplitude-level)*(amplitude+level)),level);
    const start = (mid-width+tau)%tau, end = start+2*width;
    const allowed = end <= tau ? [[start,end]] : [[start,tau],[0,end-tau]];
    rim = rim.flatMap(([a,b]) => allowed.map(([l,t]) =>
      [Math.max(l,a),Math.min(t,b)]).filter(([l,t]) => l<t));
  }
  const rimOffset = (t) => axis.map((p,i) => -sin*sin/(1+cos)*p +
    sin*(u[i]*Math.cos(t)+v[i]*Math.sin(t)));
  for (const [a,b] of rim) arc(b-a,sin,axis,rimOffset(a),rimOffset(b));
  for (const pole of cuts) {
    const f = dot(pole,axis), abs = Math.abs(f);
    if (abs>=sin) continue;
    const projection = Math.sqrt((1-abs)*(1+abs));
    const near = axis.map((p,i) => (p-f*pole[i])/projection), tangent = cross(pole,near);
    const span = Math.atan2(Math.sqrt((sin-abs)*(sin+abs)),cos);
    let l = -span, h = span;
    for (const cut of cuts) {
      if (cut === pole) continue;
      const x = dot(cut,near), y = dot(cut,tangent);
      // On this arc cos(t)>0, so the clipping condition is linear in tan(t).
      if (y>0) l = Math.max(l,Math.atan(-x/y));
      else if (y<0) h = Math.min(h,Math.atan(-x/y));
      else if (x<0) h=l;
    }
    if (h<=l) continue;
    const offset = (t) => pole.map((p,i) => -f*p +
      (f*f/(1+projection)-2*Math.sin(t/2)**2)*near[i]+Math.sin(t)*tangent[i]);
    arc(h-l,1,pole,offset(l),offset(h));
  }
  return Math.max(0,area);
}

// Values are [s power, p power, Stokes U, Stokes V] in the ray meridian
// basis (s along moment, p along s×d). At axial incidence choose s as below.
// Each entry is RGB, with one [constant, gx, gy, gz] per wavelength.
export function momentAffineInput(coefficients) {
  if (typeof coefficients !== 'function') throw TypeError('Expected an authored coefficient law');
  return declare({ kind: 'affine-direction-at-fixed-moment', coefficients });
}

export function halfMomentInput(axis, rgb) {
  if (!finite3(axis) || !length(axis) || !finite3(rgb) || rgb.some((x) => x < 0))
    throw RangeError('Invalid oriented half-space or radiance');
  const gate = Object.freeze(unit(axis)), power = Object.freeze([...rgb]);
  const channel = (values) => Object.freeze(values.map((v) => Object.freeze([v,0,0,0])));
  const dark = channel(zero), lit = channel(power.map((x) => x/2));
  const exposed = Object.freeze([lit,lit,dark,dark]), blocked = Object.freeze([dark,dark,dark,dark]);
  return declare({
    kind: 'half-moment',
    gate, power,
    coefficients: (moment) => dot(moment, gate) >= 0 ? exposed : blocked,
  });
}

export function sphereMomentResponse(ball, source) {
  if (!ball?.radius || !(ball.radius > 0) || !Number.isFinite(ball.radius) || !finite3(ball.center) ||
      ball.m?.kind !== 'dielectric' || !(ball.m.ior > 1) || !Number.isFinite(ball.m.ior) ||
      !finite3(ball.region?.sigma) || ball.region.sigma.some((x) => x < 0) ||
      !finite3(ball.region.scattering) || ball.region.scattering.some((x) => x !== 0) ||
      !sources.has(source)) return;
  const center = [...ball.center], radius = ball.radius, index = ball.m.ior, sigma = [...ball.region.sigma];
  function directional(point, outward) {
    if (!finite3(point) || !finite3(outward) || Math.abs(length(outward)-1) > 1e-10)
      throw RangeError('Expected a sphere point and unit outward direction');
    const offset = sub(point, center), r = length(offset);
    if (!r || Math.abs(r-radius) > 1e-10 * radius) throw RangeError('Point outside sphere surface');
    const normal = offset.map((x) => x/r), cosine = Math.min(1, dot(normal, outward));
    if (cosine < 0) throw RangeError('Expected exterior outgoing hemisphere');
    const backward = outward.map((x) => -x);
    const moment = cross(offset, backward), impact = length(moment);
    const sAxis = impact ? moment.map((x) => x/impact) :
      unit(cross(normal, Math.abs(normal[0]) < 0.8 ? [1, 0, 0] : [0, 1, 0]));
    const front = backward.map((x, k) => x + 2*cosine*normal[k]);
    const side = cross(sAxis, front), sineT = Math.min(1, impact/r) / index;
    const cosineT = Math.sqrt((1-sineT)*(1+sineT)), chord = 2*radius*cosineT;
    const cosineTurn = 2*sineT*sineT-1, sineTurn = 2*sineT*cosineT;
    const ds = cosine + index*cosineT, dp = index*cosine + cosineT;
    const rs = (cosine-index*cosineT)/ds, rp = (index*cosine-cosineT)/dp;
    const transmission = 4*index*cosine*cosineT, ts = transmission/(ds*ds), tp = transmission/(dp*dp);
    const reflection = [rs*rs,rp*rp,rs*rp,rs*rp], first = [ts*ts,tp*tp,ts*tp,ts*tp];
    const attenuationLoss = sigma.map((x) => -Math.expm1(-x*chord));
    const attenuation = sigma.map((x) => Math.exp(-x*chord));
    const laws = source.coefficients(moment);
    return laws.map((channels, j) => channels.map(([c, gx, gy, gz], k) => {
      const r0 = reflection[j], f = gx*front[0]+gy*front[1]+gz*front[2];
      const reflected = r0*(c+f);
      if (first[j] === 0) return reflected;
      const q = r0*attenuation[k];
      // Compute 1-q from transmission near grazing. For cross coherence
      // expand 1-rs*rp as 2*cosine*cosineT*(1+n²)/(ds*dp).
      const lostAtInterface = j === 0 ? ts : j === 1 ? tp :
        2*cosine*cosineT*(1+index*index)/(ds*dp);
      const loss = lostAtInterface+r0*attenuationLoss[k];
      // |1-q exp(iδ)|², also stable when the signed cross multiplier is negative.
      const den = (cosineTurn-q)**2+sineTurn*sineTurn;
      const transverse = gx*side[0]+gy*side[1]+gz*side[2];
      return reflected + first[j]*attenuation[k] *
        (c/loss + ((cosineTurn-q)*f+sineTurn*transverse)/den);
    }));
  }

  // Exact unoccluded Lambertian collection for this authored source class
  // through clear exterior space. Integrates the same directional response.
  function projectedRadiance(point, normal) {
    if (source.kind !== 'half-moment' || sigma.some((v) => v !== 0)) return;
    if (!finite3(point) || !finite3(normal) || Math.abs(length(normal)-1) > 1e-10) return;
    const delta = sub(center,point), distance = length(delta);
    if (!(distance > radius)) return;
    const axis = delta.map((v) => v/distance), sin = radius / distance, facing = dot(axis,normal);
    if (facing <= -sin) return [0,0,0];
    const gate = cross(source.gate, sub(point, center)), norm = length(gate);
    const theta = Math.asin(sin), cos = Math.sqrt((1-sin)*(1+sin));
    if (facing < sin) {
      const projected = horizonCutArea(axis,sin,cos,norm ? gate.map(v=>v/norm) : undefined,normal);
      return source.power.map((x) => x*projected);
    }
    // theta - sin(theta)cos(theta) from its positive small-angle integral.
    // In the far field compute it as asin(s)-s*sqrt(1-s²) via its odd series
    // only where the omitted contribution is below double roundoff.
    const sideArea = sin < 1e-3 ? sin**3*(2/3+sin*sin*(1/5+sin*sin*(3/28))) : theta-sin*cos;
    const projected = norm ? 0.5*Math.PI*sin*sin*facing + sideArea*dot(normal,gate)/norm :
      Math.PI*sin*sin*facing;
    return source.power.map((x) => x*projected);
  }
  function projectedAperture(point,chart,axis,side) {
    if(source.kind!=='half-moment' || sigma.some(x=>x!==0))return;
    const area=halfMomentAperture({center,radius},source.gate,point,chart,axis,side);
    if(!area)return;
    // Same integral of L cos(theta) dOmega as projectedRadiance.
    const flux=source.power.map(x=>x===0 || area.mass[1]===0 ? [0,0] : mul(mul(interval(x),pi),area.mass));
    return {flux,edges:area.edges};
  }
  return Object.freeze({ directional, projectedRadiance, projectedAperture });
}
