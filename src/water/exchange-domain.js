// Geometric support for the candidate integral. A segment connecting two
// amounts must stay in occupied material. Visibility alone permits a force
// across an air gap, including between adjacent disconnected droplets.
import { cross, dot, length, normalise, scale, signedDistance, sub, subtractHull } from './geometry.js';

export function corners({ min, max }) {
  return Array.from({length:8}, (_,bits) => min.map((v,i) => bits & (1<<i) ? max[i] : v));
}

function boxFaces(bounds) {
  const p = corners(bounds);
  return [[0,4,6,2],[1,3,7,5],[0,1,5,4],[2,6,7,3],[0,2,3,1],[4,5,7,6]].map(ids => ids.map(i => p[i]));
}

const inside = (hull,p) => hull.every(f => signedDistance(f,p) <= 0);
const disjoint = (a,b) => a.min.some((v,i) => v > b.max[i] || b.min[i] > a.max[i]);

export function uncovered(bounds, occupied) {
  const points = corners(bounds);
  let voids = [boxFaces(bounds)];
  for (const shape of occupied) {
    if (disjoint(bounds,shape)) continue;
    if (points.every(p => inside(shape.hull,p))) return [];
    voids = voids.flatMap(poly => subtractHull(poly,shape,0));
    if (!voids.length) break;
  }
  return voids;
}

// Half-spaces of the shadow of a finite planar face from a fixed receiver.
// The front plane excludes the segment between the eye and the face.
function shadow(points, normal, eye) {
  const distance = dot(normal,sub(eye,points[0]));
  if (distance === 0) return null;
  const front = distance > 0 ? normal : scale(normal,-1);
  const planes = [{ points: [points[0]], normal: front }];
  const center = points.reduce((s,p) => s.map((x,i) => x+(p[i]-eye[i])/points.length),[0,0,0]);
  for (let i=0; i<points.length; i++) {
    const axis = cross(sub(points[i],eye),sub(points[(i+1)%points.length],eye));
    if (!length(axis)) continue;
    const n = normalise(axis);
    planes.push({ points:[eye], normal:dot(n,center)>0 ? scale(n,-1) : n });
  }
  return { hull:planes };
}

function faceNormal(points) {
  for (let i=1; i+1<points.length; i++) {
    const n = cross(sub(points[i],points[0]),sub(points[i+1],points[0]));
    if (length(n)) return normalise(n);
  }
  return null;
}

export function visiblePieces(polygons, eye, voids, barriers) {
  let pieces = [polygons];
  function cut(mask) {
    if (mask) pieces = pieces.flatMap(poly => subtractHull(poly,mask,0));
  }
  for (const poly of voids) {
    const faces = poly.map(points => ({points,normal:faceNormal(points)})).filter(f => f.normal);
    const near = faces.filter(f => signedDistance(f,eye) > 0);
    if (!near.length) {
      // From a point on the void boundary, the entire inward tangent cone
      // enters empty space immediately. A strict interior eye has no support.
      const tangent = faces.filter(f => signedDistance(f,eye) === 0);
      if (!tangent.length) return [];
      cut({hull:tangent});
    } else for (const f of near) cut(shadow(f.points,f.normal,eye));
    if (!pieces.length) return [];
  }
  for (const face of barriers) cut(shadow(face.points,face.normal,eye));
  return pieces;
}
