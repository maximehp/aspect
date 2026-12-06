// The clipped spherical cap used by Aspect's sphere-aperture primitive, in
// floating point for the exterior point of an intersecting sheet and sphere.
export function capMass(sine, axisCosine) {
  const s2 = Math.min(1, sine * sine), v = Math.max(-1, Math.min(1, axisCosine));
  if (v >= sine) return s2 * v;
  if (v <= -sine) return 0;
  const z = Math.sqrt(1 - s2), w = Math.sqrt(Math.max(0, s2 - v*v));
  const beta = Math.atan2(w, z * Math.abs(v));
  return (Math.atan2(w,z) + s2*v*(v > 0 ? Math.PI-beta : beta) - z*w)/Math.PI;
}
