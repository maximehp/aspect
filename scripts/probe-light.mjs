// Independent CPU reference over a chosen area on a planar receiver. The
// integration includes both planar sheets and the actual filleted slat solids.
import { sceneHash } from './studio-response-file.mjs';
import { buildRoom } from '../src/room.js';
import {referenceGeometry,dot,cross,scale,unit,advance} from './reference-geometry.mjs';

const [id = 'bench-seat-bottom', u = '0', v = '0', side = 'front', degrees = '24', count = '524288'] = process.argv.slice(2);
const iu = Number(u), iv = Number(v), paths = Number(count);
const token = degrees.endsWith('rad') ? degrees.slice(0, -3) : degrees;
const radians = degrees.endsWith('rad') ? Number(token) : Number(token)*Math.PI/180;
const angle = degrees.endsWith('rad') ? radians*180/Math.PI : Number(degrees);
if (!token.trim() || !['front', 'back'].includes(side) || !Number.isFinite(angle) || !Number.isSafeInteger(paths) || paths < 2) {
  throw new Error('Expected a front/back side, a finite blind angle and at least two paths.');
}
// The optional final JSON argument accepts the same authored room edits as play.
const edits = process.argv[8] ? JSON.parse(process.argv[8]) : {};
const measurement = process.argv[9] ? JSON.parse(process.argv[9]) : null;
const room = measurement?.sceneFile
  ? JSON.parse(await (await import('node:fs/promises')).readFile(measurement.sceneFile, 'utf8'))
  : buildRoom({ ...edits, angle: radians });
const target = room.rectangles.findIndex(r => r.id === id);
if (target < 0) throw new Error('Unknown planar receiver: ' + id);
// Keep the original observation areas comparable when the renderer changes.
const bins = axis => Math.min(5, Math.max(1, Math.ceil(Math.hypot(...axis))));
const grid = { nu: bins(room.rectangles[target].axisU), nv: bins(room.rectangles[target].axisV) };
if (![iu, iv].every(Number.isInteger) || iu < 0 || iu >= grid.nu || iv < 0 || iv >= grid.nv) {
  throw new Error('Area index outside the ' + grid.nu + ' × ' + grid.nv + ' surface grid.');
}

const {faces,trace}=referenceGeometry(room);
let state = 123456789;
function random() {
  state ^= state << 13; state ^= state >>> 17; state ^= state << 5;
  return ((state >>> 0) + 0.5)/4294967296;
}
// Independent checks of finite lamp segments and integrated one-sided emission.
// Use the same authored geometry and ray intersections as the full path tracer.
if (measurement?.sections || measurement?.emission) {
  const face=faces[target], sign=side==='front' ? 1 : -1;
  function point(u,v) {return advance(advance(face.center,face.axisU,2*u-1),face.axisV,2*v-1);}
  if (measurement.sections) {
    let queries=0, mismatches=0, maxBoundaryShift=0, unmatchedEdges=0;
    for (const {v,litU} of measurement.sections) {
      const lit=u=>{
        const p=point(u,v), d=room.lightPosition.map((x,i)=>x-p[i]);
        return sign*dot(d,face.normal)>0 && !trace(p,d,target,true);
      };
      const edges=[...new Set(litU.flat().filter(x=>x>1e-8 && x<1-1e-8))].sort((a,b)=>a-b);
      const cuts=[0,...edges,1];
      for(let i=1;i<cuts.length;i++) for(const f of [.001,.25,.5,.75,.999]) {
        const u=cuts[i-1]+f*(cuts[i]-cuts[i-1]);
        mismatches+=Number(lit(u)!==litU.some(([a,b])=>u>a && u<b));
        queries++;
      }
      for(let i=0;i<edges.length;i++) {
        const at=edges[i], step=.25*Math.min(at-cuts[i],cuts[i+2]-at);
        let a=at-step,b=at+step;
        const state=lit(a);
        if(lit(b)===state) {unmatchedEdges++; continue;}
        for(let j=0;j<42;j++) {
          const m=(a+b)/2;
          if(lit(m)===state)a=m; else b=m;
        }
        maxBoundaryShift=Math.max(maxBoundaryShift,Math.abs((a+b)/2-at)*2*Math.hypot(...face.axisU));
      }
    }
    console.log(JSON.stringify({queries,mismatches,unmatchedEdges,maxBoundaryShiftMetres:maxBoundaryShift}));
  } else {
    let received=0;
    const hitCounts=new Map(), objects=[...room.rectangles,...room.roundedBoxes];
    for(let i=0;i<paths;i++) {
      const p=point(random(),random()), r2=random(), theta=2*Math.PI*random();
      const d=advance(advance(scale(face.tangent,Math.sqrt(r2)*Math.cos(theta)),
        face.bitangent,Math.sqrt(r2)*Math.sin(theta)),face.normal,sign*Math.sqrt(1-r2));
      const id=trace(p,d,target)[0];
      if(id>=0){received++;const key=objects[id].id;hitCounts.set(key,1+(hitCounts.get(key)||0));}
    }
    const gain=received/paths;
    console.log(JSON.stringify({paths,gain,standardError:Math.sqrt(gain*(1-gain)/(paths-1)),
      destinations:Object.fromEntries([...hitCounts].map(([key,count])=>[key,count/paths]))}));
  }
  process.exit(0);
}
if (measurement?.via) {
  const { referencePath } = await import('./reference-path.js');
  console.log(JSON.stringify(referencePath({room,faces,target,side,path:measurement,paths,trace,random,dot,scale,advance})));
  process.exit(0);
}

const region = measurement?.region;
const pointUV = measurement?.pointUV;
if (pointUV && (region || !Array.isArray(pointUV) || pointUV.length !== 2 ||
    !pointUV.every(v => Number.isFinite(v) && v >= 0 && v <= 1)))
  throw RangeError('Expected one observation point in the unit square');
if (measurement && !pointUV && (!Array.isArray(region) || region.length !== 4 ||
    !region.every(v => Number.isFinite(v) && v >= 0 && v <= 1) ||
    region[0] >= region[1] || region[2] >= region[3])) {
  throw RangeError('Expected observation bounds in the unit square');
}
// One value per complete path in each bin gives the sampling error of the
// individual bounce orders, including covariance within the final tail.
const binsByDepth = measurement?.orders && Array.from({ length: 4 }, () => ({
  sum: [0, 0, 0], squares: [0, 0, 0], path: [0, 0, 0],
}));
const shapes = [...room.rectangles, ...room.roundedBoxes];
const observed = measurement?.firstSurface && Array.from({length:shapes.length+1}, () =>
  ({ hits:0, energy:[0,0,0], squares:[0,0,0] }));
// Count all emission received before and after the first departure from an
// authored set. The optical path and random generator are identical in either mode.
const interior = measurement?.exitFrom && new Set(measurement.exitFrom);
if (interior && (!interior.has(id) || [...interior].some(name => !shapes.some(s => s.id === name))))
  throw RangeError('The interior must contain the receiver and name actual scene surfaces.');
// Optional independent reference for unit diffuse radiance on an exterior
// parallelogram, or its density at a single point. Stop at the first departure.
const source = measurement?.diffuseSource;
const vector = a => Array.isArray(a) && a.length===3 && a.every(Number.isFinite);
if (source && (!interior || !vector(source.center) || !vector(source.normal) ||
    Math.abs(Math.hypot(...source.normal)-1)>1e-10 || (!!source.axisU !== !!source.axisV) ||
    (source.axisU && (!vector(source.axisU) || !vector(source.axisV)))))
  throw RangeError('A diffuse source needs an interior, centre, unit normal and optional pair of half axes.');
const sourceArea = source?.axisU ? 4*Math.hypot(...cross(source.axisU,source.axisV)) : 1;
const exitStats = new Map();
function addExit(key, value) {
  let bin = exitStats.get(key);
  if (!bin) exitStats.set(key, bin = {sum:[0,0,0], squares:[0,0,0]});
  for (let c=0; c<3; c++) { bin.sum[c] += value[c]; bin.squares[c] += value[c]**2; }
}
const first = [0,0,0], later = [0,0,0], sumSquares = [0,0,0];
for (let sample=0; sample<paths; sample++) {
  let firstId = shapes.length, firstOutside = null, exitEdge = null;
  const insideEnergy = interior && [0,0,0];
  let i = target, f = faces[i], sign = side === 'front' ? 1 : -1;
  const u = pointUV ? 2*pointUV[0]-1 : region ? 2 * (region[0] + random() * (region[1] - region[0])) - 1 : 2*(iu+random())/grid.nu-1;
  const v = pointUV ? 2*pointUV[1]-1 : region ? 2 * (region[2] + random() * (region[3] - region[2])) - 1 : 2*(iv+random())/grid.nv-1;
  if (binsByDepth) for (const bin of binsByDepth) bin.path.fill(0);
  let position = advance(advance(f.center,f.axisU,u),f.axisV,v);
  const weight = [1,1,1], energy = [0,0,0];
  for (let depth=0; ; depth++) {
    if (depth > 0) {
      const light = source?.axisU ? advance(advance(source.center,source.axisU,2*random()-1),source.axisV,2*random()-1)
        : source?.center ?? room.lightPosition;
      const d = light.map((x,k) => x-position[k]), r2 = dot(d,d);
      const cosine = sign*dot(d,f.normal)/Math.sqrt(r2);
      const emission = source ? sourceArea*Math.max(0,-dot(d,source.normal))/(Math.PI*Math.sqrt(r2)) : 1;
      const visibleLamp=cosine>0 && emission>0 && !trace(position,d,i,true);
      const emitted=[0,0,0];
      if(!source && shapes[i].emission)for(const term of shapes[i].emission){
        const value=term.powers.reduce((s,p,k)=>s*(position[k]-shapes[i].center[k])**p,1);
        for(let c=0;c<3;c++)emitted[c]+=value*term.rgb[c];
      }
      if (visibleLamp || emitted.some(x=>x!==0)) {
        for (let c=0; c<3; c++) {
          const value = weight[c]*(emitted[c]+(visibleLamp?f.color[c]*(source ? emission : room.lampRGB[c])*cosine/r2:0));
          (depth === 1 ? first : later)[c] += value;
          energy[c] += value;
          if (insideEnergy && firstOutside === null) insideEnergy[c] += value;
          if (binsByDepth) binsByDepth[Math.min(3, depth - 1)].path[c] += value;
        }
      }
    }
    for (let c=0; c<3; c++) weight[c] *= f.color[c];
    if (depth >= 2) {
      const survival = Math.min(.95, Math.max(...f.color));
      if (random() >= survival) break;
      for (let c=0; c<3; c++) weight[c] /= survival;
    }
    const r2 = random(), phi = 2*Math.PI*random(), r = Math.sqrt(r2);
    const direction = advance(advance(scale(f.tangent,r*Math.cos(phi)),f.bitangent,r*Math.sin(phi)),
      f.normal,sign*Math.sqrt(1-r2));
    const [next, distance, nextFace] = trace(position,direction,i);
    if (next < 0) break;
    if (depth === 0) firstId = next;
    if (interior && firstOutside === null && !interior.has(shapes[next].id)) {
      firstOutside = shapes[next].id;
      exitEdge = shapes[i].id + ' -> ' + firstOutside;
      if (source) break;
    }
    position = advance(position,direction,distance);
    i = next;
    f = nextFace;
    sign = dot(f.normal,direction) < 0 ? 1 : -1;
  }
  if (insideEnergy) {
    addExit('(inside)', insideEnergy);
    const outside = energy.map((v,c) => v-insideEnergy[c]);
    addExit('(all outside)', outside);
    if (firstOutside !== null) {
      addExit(firstOutside, outside);
      addExit(exitEdge, outside);
    }
  }
  if (observed) {
    const bin=observed[firstId];
    bin.hits++;
    for(let c=0;c<3;c++){bin.energy[c]+=energy[c];bin.squares[c]+=energy[c]*energy[c];}
  }
  if (binsByDepth) {
    for (const bin of binsByDepth) for (let c = 0; c < 3; c++) {
      bin.sum[c] += bin.path[c];
      bin.squares[c] += bin.path[c] * bin.path[c];
    }
  }
  for (let c=0; c<3; c++) sumSquares[c] += energy[c]*energy[c];
}

const reference = first.map((value,c) => (value+later[c])/paths);
const standardError = reference.map((mean,c) => Math.sqrt(Math.max(0,sumSquares[c]/paths-mean*mean)/(paths-1)));
const orders = binsByDepth && binsByDepth.map(bin => {
  const mean = scale(bin.sum, 1 / paths);
  return {
    mean,
    standardError: mean.map((v, c) => Math.sqrt(Math.max(0, bin.squares[c] / paths - v*v) / (paths-1))),
  };
});
const exitResponse = interior && Object.fromEntries([...exitStats].map(([key, bin]) => {
  const mean = scale(bin.sum, 1/paths);
  const standardError = mean.map((v,c) => Math.sqrt(Math.max(0,bin.squares[c]/paths-v*v)/(paths-1)));
  return [key,{mean,standardError}];
}));
const firstSurface = observed && Object.fromEntries(observed.flatMap((bin,i) => {
  if (!bin.hits) return [];
  const fraction=bin.hits/paths, mean=bin.energy.map(x=>x/paths);
  return [[shapes[i]?.id ?? '(escape)', { fraction, massSE:Math.sqrt(fraction*(1-fraction)/(paths-1)),
    mean, standardError:mean.map((x,k)=>Math.sqrt(Math.max(0,bin.squares[k]/paths-x*x)/(paths-1))) }]];
}));
console.log(JSON.stringify({ id, iu, iv, side, ...(measurement?.sceneFile ? {sceneFile:measurement.sceneFile} : {angle}), paths,
  ...(exitResponse && {exitFrom:[...interior],exitResponse}), ...(firstSurface && {firstSurface}), ...(process.argv[8] ? { edits } : {}), reference, standardError,
  ...(region && { region }), ...(pointUV && { pointUV, sceneHash:sceneHash(room) }), ...(orders && { orders }),
  firstReflected: scale(first,1/paths), laterReflected: scale(later,1/paths) }, null, 2));
