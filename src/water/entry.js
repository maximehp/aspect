// A fast body entering water can lift some of the displaced amount out of
// the pocket. The actual waterline gives the departure sites and directions.
import { cross, dot, length, normalise, plus, scale, sub, waterline } from './geometry.js';
import { retain } from './flight.js';

export function ejectAtWaterline(pocket, body, displacement, time, dt, gravity, arcs) {
  if (!(displacement > 0) || !pocket.amount || body.shape.sheet) return;
  const m = pocket.shape.middle;
  const plane = { normal: normalise([-pocket.slope[0],1,-pocket.slope[1]]),
    points: [[m[0],pocket.level,m[2]]] };
  const polygon = waterline(body.shape, plane);
  if (polygon.length < 3) return;
  const sites = [];
  let total = 0;
  for (let i = 0; i < polygon.length; i++) {
    const p = polygon[i], edge = sub(polygon[(i+1)%polygon.length],p);
    const width = length(edge), point = plus(p,edge,.5);
    if (!width || pocket.shape.hull.some(f => dot(f.normal,sub(point,f.points[0])) > pocket.shape.tolerance)) continue;
    const relative = sub(body.velocityAt(point), pocket.velocityAt(point));
    const inwardSpeed = -dot(relative,plane.normal);
    if (inwardSpeed <= 0) continue;
    const kineticHead = inwardSpeed*inwardSpeed/(2*gravity);
    const capillaryLength = Math.sqrt(.072/(pocket.density*gravity));
    if (kineticHead <= capillaryLength) continue;
    const weight = width*inwardSpeed*(1-capillaryLength/kineticHead);
    sites.push({ point, weight, relative, outward: normalise(cross(edge,plane.normal)), inwardSpeed });
    total += weight;
  }
  if (!total) return;
  const lifted = Math.min(pocket.amount, .18*displacement);
  pocket.amount -= lifted;
  for (const { point, weight, relative, outward, inwardSpeed } of sites) {
    const velocity = plus(plus(plus(pocket.velocityAt(point),relative,.2),outward,.45*inwardSpeed),plane.normal,.55*inwardSpeed);
    retain(arcs, { first: time, last: time+dt, rate: lifted*(weight/total)/dt, origin: point,
      velocity, acceleration: [0,-gravity,0], from: body.id });
  }
}
