// Isolated integral identities. No material clock or scene is advanced.
import assert from 'node:assert/strict';
import { ballMomentCache } from '../src/water/ball-moments.js';
import { slabBallMoments } from '../src/water/ball-sections.js';
import { ballSector, octants, splitSector } from '../src/water/ball-sectors.js';
import { dot, plus } from '../src/water/geometry.js';
import { volumeOwner } from '../src/water/volume-domain.js';
import { extensionForms, extensionMetric } from '../src/water/volume-moments.js';
import { radialBoxMetric } from '../src/water/volume-displacement.js';
import { displacementDomain, sectorMetric } from '../src/water/volume-fiber.js';

function cube(lo,hi) {
  return {vertices:[[lo,0,0],[hi,0,0],[hi,1,0],[lo,1,0],[lo,0,1],[hi,0,1],[hi,1,1],[lo,1,1]],
    faces:[[0,3,2,1],[4,5,6,7],[0,1,5,4],[3,7,6,2],[0,4,7,3],[1,2,6,5]]};
}
function pair(a,b) {
  return {A:a,B:b,a:a.blocks[0],b:b.blocks[0],weight:a===b ? .5 : 1,forms:extensionForms(a,b)};
}

const orthant=octants().at(-1), clipped=ballMomentCache()([0,0,0],[1,1,1]);
const split=splitSector(orthant,[.7,-1,.2]).map(ballSector);
let sphereError=0;
for(let i=0;i<=7;i++) for(let j=0;j<=7-i;j++) for(let k=0;k<=7-i-j;k++) {
  const p=[i,j,k];
  sphereError=Math.max(sphereError,Math.abs(clipped(p)-split.reduce((s,part)=>s+part.moment(p),0)));
}
assert.ok(sphereError<3e-15);

// Integrate slices from their own widths. At the pole the remaining cap
// has volume πd²(1-d/3). For a disk quadrant its first x moment lies
// between the integrals of [h(2-d)]^(3/2)/3 and (2h)^(3/2)/3.
let sliceRelative=0;
function sliceClose(value,reference) {
  const error=Math.abs(value/reference-1);
  sliceRelative=Math.max(sliceRelative,error);
  assert.ok(error<8e-14,`${value} versus ${reference}`);
}
for(const d of [2**-8,2**-25,2**-52]) {
  const cap=slabBallMoments([-1,-1,1-d],[1,1,1]);
  sliceClose(cap([0,0,0]),Math.PI*d*d*(1-d/3));
  assert.equal(cap([1,0,0]),0);
  const quadrant=slabBallMoments([0,0,1-d],[1,1,1]);
  const upper=2**1.5*(2/15)*d**2.5,moment=quadrant([1,0,0]);
  assert.ok(moment<=upper*(1+2e-14) && moment>=upper*(1-d/2)**1.5*(1-2e-14));
  const mid=slabBallMoments([-1,.5,-1],[1,.5+d,1]);
  sliceClose(mid([0,0,0]),Math.PI*d*(.75-.5*d-d*d/3));
  const axis=slabBallMoments([0,-1,-1],[d,1,1]);
  sliceClose(axis([3,0,0]),Math.PI*d**4*(.25-d*d/6));
}
for(const [a,b] of [[-.83,-.28],[-.23,.66],[.4,.91]]) {
  const lo=[-1,0,a],hi=[0,1,b],direct=slabBallMoments(lo,hi),reference=ballMomentCache()(lo,hi);
  for(const p of [[0,0,0],[3,0,0],[1,2,1],[2,3,2]]) sliceClose(direct(p),reference(p));
}

const water=volumeOwner({id:'a',parts:[cube(-1,0)]},true,1,0);
const solid=volumeOwner({id:'b',parts:[cube(0,1)]},false,1,11), adjacent=pair(water,solid);
let translationError=0;
for(const r of [1/32,.75,1]) {
  const k=radialBoxMetric(adjacent,r);
  const normal=Math.PI*r**6/12-16*r**7/105+r**8/48, tangent=Math.PI*r**6/24-4*r**7/35+r**8/48;
  translationError=Math.max(translationError,Math.abs(k[0][0]-normal),Math.abs(k[1][1]-tangent));
  assert.ok(Math.abs(k[0][0]-normal)<1e-13*normal && Math.abs(k[1][1]-tangent)<1e-13*tangent);
}
const full=extensionMetric(adjacent.forms,adjacent.a,adjacent.b,1), radial=radialBoxMetric(adjacent,4);
const fullError=Math.max(...full.map((row,i)=>Math.max(...row.map((x,j)=>Math.abs(x-radial[i][j])))));
assert.ok(fullError<3e-14);

// In barycentric coordinates the overlap of a tetrahedron with itself
// translated by r has volume V (1 - sum max(0,-grad(lambda_i)·r))_+^3.
// This oracle does not clip either tetrahedron or integrate face tetrahedra.
const tet={vertices:[[0,0,0],[1,0,0],[.2,1,0],[.1,.3,1]],faces:[[0,2,1],[0,1,3],[0,3,2],[1,2,3]]};
const owner=volumeOwner({id:'t',parts:[tet],gradient:[[0,2,0],[0,0,0],[0,0,0]]},true,1,0);
const r=.2, grads=[[1,-.2,-.04],[0,1,-.3],[0,0,1],[-1,-.8,-.66]];
const exact=sectorMetric(displacementDomain(pair(owner,owner),r));
assert.ok(exact);
const q=owner.incoming;
const calculated=exact.metric.reduce((s,row,i)=>s+q[i]*row.reduce((a,v,j)=>a+v*q[j],0),0);
let cones=octants(),reference=0;
for(const g of grads) cones=cones.flatMap(loop=>splitSector(loop,g) ?? [loop]);
for(const loop of cones) {
  const sector=ballSector(loop);
  const h=grads.filter(g=>dot(g,sector.mid)<0).reduce((s,g)=>plus(s,g,r),[0,0,0]);
  assert.ok(Math.hypot(...h)<1);
  let poly=new Map([[0,1]]);
  for(let degree=0;degree<3;degree++) {
    const next=new Map(poly);
    for(const [k,v] of poly) h.forEach((c,i)=>{
      const j=k+8**i;
      next.set(j,(next.get(j) ?? 0)+v*c);
    });
    poly=next;
  }
  for(const [k,c] of poly) reference+=2*owner.volume*r**7*c*sector.moment([2+k%8,2+Math.floor(k/8)%8,Math.floor(k/64)]);
}
const tetraRelative=Math.abs(calculated-reference)/reference;
assert.ok(tetraRelative<1e-12);
console.log({sliceRelative,sphereError,translationError,fullError,tetraSectors:exact.sectors,tetraRelative});
