// Homogeneous inviscid flow (U(y,z), V(z), 0) with y-acceleration H(z) a(t).
// Profiles are immutable, pure functions in world coordinates.
export function createForcedShear({ U, V, H }, state = { time: 0, impulse: 0, travel: 0 }) {
  if ([U, V, H].some(profile => typeof profile !== 'function')) {
    throw new TypeError('Expected three spatial profiles U(y,z), V(z) and H(z).');
  }
  let { time, impulse, travel } = state;
  if (![time, impulse, travel].every(Number.isFinite) || time < 0) {
    throw new RangeError('Invalid initial shear state.');
  }

  // Inputs are the integral of a(s) and the integral of (dt - s) a(s)
  // over this interval, with s measured from the start of the interval.
  function advanceIntegrated(dt, inputImpulse, inputTravel) {
    const nextTime = time + dt;
    const nextImpulse = impulse + inputImpulse;
    const nextTravel = travel + (dt * impulse + inputTravel);
    if (!Number.isFinite(dt) || dt < 0 || !Number.isFinite(inputImpulse) || !Number.isFinite(inputTravel) ||
        !Number.isFinite(nextTime) || !Number.isFinite(nextImpulse) || !Number.isFinite(nextTravel) ||
        (dt === 0 && (inputImpulse !== 0 || inputTravel !== 0))) {
      throw new RangeError('Invalid duration, forcing integrals or resulting shear state.');
    }
    time = nextTime;
    impulse = nextImpulse;
    travel = nextTravel;
  }

  function sample(y, z, base, weight, out, offset) {
    const shift = time * base + travel * weight;
    out[offset] = U(y - shift, z);
    out[offset + 1] = base + impulse * weight;
    out[offset + 2] = 0;
    return out;
  }

  return {
    advance(dt, amplitude = 0) {
      if (!Number.isFinite(amplitude)) throw new RangeError('Expected a finite forcing amplitude.');
      const inputImpulse = amplitude * dt;
      advanceIntegrated(dt, inputImpulse, (0.5 * inputImpulse) * dt);
    },
    advanceIntegrated,
    snapshot() { return { time, impulse, travel }; },
    // The field is independent of x. Supply an output vector to reuse storage.
    velocityAt(y, z, out = [0, 0, 0], offset = 0) {
      return sample(y, z, V(z), H(z), out, offset);
    },
    // Cache only the time-independent profiles. This reader follows later steps.
    prepareLayer(z) {
      const base = V(z), weight = H(z);
      return (y, out = [0, 0, 0], offset = 0) => sample(y, z, base, weight, out, offset);
    }
  };
}
