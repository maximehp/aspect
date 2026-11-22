const width = 6, depth = 3, gravity = 9.81, density = 1000;
const polygon = [[2.30,-1.02],[2.54,-1.34],[3.20,-1.26],[3.39,-0.86],
  [2.99,-0.91],[2.86,-0.54],[2.48,-0.66]];
// Neutral uniform solid, with coincident centers of mass and buoyancy.
let area = 0, cx = 0, cy = 0, polar = 0;
for (const [i,[x,y]] of polygon.entries()) {
  const [u,v] = polygon[(i+1)%polygon.length], cross = x*v-y*u;
  area += cross/2; cx += (x+u)*cross/6; cy += (y+v)*cross/6;
  polar += cross*(x*x+x*u+u*u+y*y+y*v+v*v)/12;
}
const center = [cx/area,cy/area], bodyMass = density*area;
const inertia = density*(polar-area*(center[0]**2+center[1]**2));
export const specimen = { width, depth, gravity, density, polygon, center, bodyMass, inertia };
