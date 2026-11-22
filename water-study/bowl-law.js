// Exact affine solutions of the nonlinear hydrostatic equations on a parabolic bed.
// Coordinates x,z are relative to a bowl on a horizontal frictionless translation stage.
import {gravity as g,density as rho} from './hydrostatic.js';
export {g,rho};
export const H=.039, R=.25, rim=.473, bowlMass=3.2, bowlYawInertia=.32;
export const curvature=H/(R*R), volume=Math.PI*R*R*H/2, mass=rho*volume;
export const inertia=mass*R*R/3, omega=Math.sqrt(2*g*curvature);
const share=mass/(mass+bowlMass);
export function stage(s){
  return {x:-share*s.x,z:-share*s.z,vx:-share*s.vx,vz:-share*s.vz,
    fx:mass*omega*omega*s.x, fz:mass*omega*omega*s.z};
}
