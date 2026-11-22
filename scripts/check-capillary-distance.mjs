import assert from 'node:assert/strict';

// At f''(rho0)=0 the *linearized* 1D density obeys r_tt=-alpha² r_xxxx.
// A compact smooth pulse starts at rest. At x=2 every initial spatial
// derivative vanishes, yet the real part of the free Schrödinger kernel
// carries a density perturbation there. Use scaled units alpha=1.
const bump = y => Math.abs(y) < 1 ? Math.exp(1 - 1/(1-y*y)) : 0;
function integrate(f, lo, hi, n) {
  const h=(hi-lo)/n;
  let sum=f(lo)+f(hi);
  for (let j=1;j<n;j++) sum+=(j%2 ? 4 : 2)*f(lo+j*h);
  return sum*h/3;
}
const x=2, t=.4;
const kernel = n => integrate(y => bump(y)*Math.cos((x-y)**2/(4*t)-Math.PI/4),-1,1,n)
  /Math.sqrt(4*Math.PI*t);
// On the real line the even initial profile has a real cosine transform.
// This integral uses the independent oscillator for each wave number.
function transform(limit, n) {
  return integrate(k => {
    const initial=integrate(y=>bump(y)*Math.cos(k*y),0,1,256);
    return initial*Math.cos(k*x)*Math.cos(k*k*t);
  },0,limit,n)*2/Math.PI;
}
const responses=[kernel(512),kernel(1024),transform(64,4096),transform(128,16384)];
assert.ok(Math.abs(responses[0]-responses[1])<1e-12);
assert.ok(Math.abs(responses[3]-responses[1])<1e-7);
assert.ok(Math.abs(responses[1])>.01);
console.log({probe:x,time:t,initialAtProbe:bump(x),normalizedResponse:responses});
