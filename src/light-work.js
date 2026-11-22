// Workers and individual benchmark processes have independent counters.
// These counters live at mathematical entry points, including the verification
// integrator. Accidentally restoring transport to the raster loop fails a frame.
export const lightWork = { sceneCompilations: 0, transferIntegrations: 0, equilibriumSolves: 0 };
let presenting = false;
export function transferIntegral() {
  if (presenting) throw Error('Physical integration during presentation');
  lightWork.transferIntegrations++;
}
export function equilibriumSolve() {
  if (presenting) throw Error('Equilibrium solve during presentation');
  lightWork.equilibriumSolves++;
}
export function presentation(operation) {
  const previous = presenting;
  presenting = true;
  try {
    return operation();
  } finally {
    presenting = previous;
  }
}
