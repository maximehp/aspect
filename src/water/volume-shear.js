// A transverse cubic in a material coordinate. Both displacement and
// velocity are in world units. Since n·D(t)=0, X -> X+D(n·(X-o))
// preserves volume and has inverse x -> x-D(n·(x-o)).
import { contains, cross, dot, length, plus, scale, sub } from './geometry.js';
import { blossom, restrict } from './curve-fibers.js';
import { separateChart } from './curve-separation.js';
import { chartProjection } from './curve-projection.js';
import { axes } from './volume-moments.js';
import { motionCoordinates, volumeOwner } from './volume-domain.js';
import { cutGroup } from './volume-support.js';
import { gauss } from './ball-sections.js';
import { factorSystem } from './section-linear.js';
import { volumeBoundary } from './volume-boundary.js';

export const incomingRemainder=Symbol('incoming cubic remainder');
const zero=()=>[0,0,0];
const lerp=(a,b,t)=>plus(a,sub(b,a),t);
const valid=v=>Array.isArray(v) && v.length===3 && v.every(Number.isFinite);
const depth=(s,p)=>dot(s.coordinate,sub(p,s.origin));
function value(c,t) { return blossom(c,t,t,t); }
function departure(c) {
  return Math.max(length(sub(c[1],lerp(c[0],c[3],1/3))),length(sub(c[2],lerp(c[0],c[3],2/3))));
}
// A curved boundary can be instantaneously still. When the stored
// velocity is entirely affine, absorb it into the affine field and use
// the existing displacement curvature as a trial direction with zero
// incoming amplitude. The occupied map and its physical velocity agree.
function occupiedChart(record) {
  const s=record?.s;
  if(!s || !departure(s.displacement)) return null;
  if(departure(s.velocity)) return record;
  const slope=sub(s.velocity[3],s.velocity[0]),affine=record.affine.map((row,i)=>plus(row,s.coordinate,slope[i]));
  const base=p=>plus(plus(record.base(p),s.velocity[0]),slope,depth(s,p));
  const owner={...record.owner,incoming:motionCoordinates(record.owner,{gradient:affine,velocity:base(record.owner.center)})};
  const d=s.displacement,unit=departure(d);
  const velocity=d.map((c,i)=>scale(sub(c,lerp(d[0],d[3],i/3)),1/unit));
  return {owner,affine,base,s:{...s,velocity},incomingAmplitude:0};
}
function gradient(o,q) {
  return axes.map((_,r)=>axes.map((_,k)=>o.modes.reduce((v,m,j)=>v+q[j]*m[k+1][r],0)/o.length));
}
function mesh(shape,map) {
  return {vertices:shape.vertices.map(map),faces:shape.mesh.faces};
}

function readRegion(source,density) {
  const owner=volumeOwner(source,true,density,0),origin=source.velocityOrigin ?? owner.center;
  if(!valid(origin)) throw RangeError('Expected a finite velocity origin.');
  const affine=gradient(owner,owner.incoming),base=p=>plus(owner.incoming.slice(0,3),affine.map(row=>dot(row,sub(p,origin))));
  const s=source.shear;
  if(s===undefined) return {owner,base,affine};
  if(!s) throw RangeError('Expected a cubic shear record.');
  if(!valid(s.origin) || !valid(s.coordinate) || !(dot(s.coordinate,s.coordinate)>0 && Number.isFinite(dot(s.coordinate,s.coordinate))))
    throw RangeError('Expected a finite shear origin and a nonzero material coordinate.');
  const displacement=s.displacement ?? Array.from({length:4},zero);
  for(const controls of [s.velocity,displacement]) {
    if(!Array.isArray(controls) || controls.length!==4 || !controls.every(valid))
      throw RangeError('Expected four cubic shear controls.');
    for(const c of controls) if(Math.abs(dot(c,s.coordinate))>32*Number.EPSILON*length(c)*length(s.coordinate))
      throw RangeError('Shear controls must be tangent to their material sections.');
  }
  const vertices=owner.shapes.flatMap(shape=>shape.vertices),t=vertices.map(p=>depth(s,p));
  const eps=128*Number.EPSILON+length(s.coordinate)*Math.max(...owner.shapes.map(p=>p.tolerance));
  if(Math.min(...t)<-eps || Math.max(...t)>1+eps) throw RangeError('Material coordinate is outside the cubic shear interval.');
  return {owner,base,affine,s:{...s,displacement}};
}

// The twenty degree-three Bernstein polynomials on a tetrahedron have
// equal integrals. Multiplication by barycentric coordinate k multiplies
// each integral by (multiplicity(k)+1)/7. This yields all affine virtual
// work of the cubic on the actual occupied part, including its torque.
function massProjection(o,s,lo,hi,controls) {
  const moments=Array.from({length:4},zero);
  for(const shape of o.shapes) for(const face of shape.hull) for(let j=1;j+1<face.points.length;j++) {
    const p=[shape.middle,face.points[0],face.points[j],face.points[j+1]];
    const volume=dot(sub(p[1],p[0]),cross(sub(p[2],p[0]),sub(p[3],p[0])))/6;
    if(!(volume>0)) continue;
    const r=p.map(x=>scale(sub(x,o.center),1/o.length)),sum=r.reduce((a,b)=>plus(a,b),zero());
    const t=p.map(x=>(depth(s,x)-lo)/(hi-lo)),w=volume*o.density/20;
    for(let i=0;i<4;i++) for(let k=i;k<4;k++) for(let m=k;m<4;m++) {
      const v=blossom(controls,t[i],t[k],t[m]),center=plus(plus(plus(sum,r[i]),r[k]),r[m]);
      moments[0]=plus(moments[0],v,w);
      for(let d=0;d<3;d++) moments[1+d]=plus(moments[1+d],v,w*center[d]/7);
    }
  }
  const rhs=o.modes.map(mode=>mode.reduce((v,row,i)=>v+dot(row,moments[i]),0));
  return Array.from(factorSystem(o.inertia)(rhs));
}

// The affine projection accounts for all constant and linear virtual
// work. Keep its orthogonal remainder at material labels after the drift.
export function reprojectRemainder(o,r) {
  const nodes=o.shapes.flatMap(shape=>shape.vertices.map(p=>depth(r.s,p)));
  const lo=Math.min(...nodes),hi=Math.max(...nodes);
  const q=massProjection(o,r.s,lo,hi,restrict(r.s.velocity,lo,hi));
  const g=gradient(o,q),v=q.slice(0,3);
  const old=plus(r.velocity,r.gradient.map(row=>dot(row,sub(o.center,r.center))));
  return {dv:sub(v,old),dg:g.map((row,i)=>sub(row,r.gradient[i])),
    remainder:{s:r.s,center:o.center,velocity:v,gradient:g,bound:r.bound+Math.max(...o.shapes.flatMap(shape=>shape.vertices.map(p=>
      length(plus(sub(v,old),g.map((row,i)=>dot(sub(row,r.gradient[i]),sub(p,o.center))))))))}};
}

export function remainderVelocity(r,p) {
  return sub(value(r.s.velocity,depth(r.s,p)),plus(r.velocity,r.gradient.map(row=>dot(row,sub(p,r.center)))));
}

// Degree-six positive cubature of the squared remainder. The Duffy
// Jacobian adds two powers in u and one in v on the reference tetrahedron.
export function remainderMass(o) {
  if(o.remainderMass!==undefined) return o.remainderMass;
  let mass=0;
  for(const shape of o.shapes) for(const face of shape.hull) for(let j=1;j+1<face.points.length;j++) {
    const p=shape.middle,a=sub(face.points[0],p),b=sub(face.points[j],p),c=sub(face.points[j+1],p);
    const volume6=dot(a,cross(b,c));
    if(volume6<=0) continue;
    for(const [u,wu] of gauss(5)) for(const [v,wv] of gauss(4)) for(const [w,ww] of gauss(4)) {
      const point=plus(plus(plus(p,a,u),b,(1-u)*v),c,(1-u)*(1-v)*w);
      const r=remainderVelocity(o.remainder,point);
      mass+=o.density*volume6*(1-u)**2*(1-v)*wu*wv*ww*dot(r,r);
    }
  }
  return o.remainderMass=mass;
}

// A secant plus the largest Bernstein control departure majorizes the
// normal component throughout a contact face. Projecting the coordinate
// into the plane bounds its range even across a clipped contact polygon.
export function normalRemainderUpper(o,p,n) {
  const r=o.remainder;
  if(!r) return 0;
  const s=r.s,t=depth(s,p),tangent=plus(s.coordinate,n,-dot(n,s.coordinate));
  const ds=o.shapes.flatMap(shape=>shape.vertices.map(v=>dot(tangent,sub(v,p))));
  const lo=t+Math.min(0,...ds),hi=t+Math.max(0,...ds);
  const projected=dot(n,plus(r.velocity,r.gradient.map(row=>dot(row,sub(p,r.center)))));
  if(!(hi>lo)) return dot(n,value(s.velocity,t))-projected;
  const c=restrict(s.velocity,lo,hi).map(v=>dot(n,v)),slope=c[3]-c[0];
  return c[0]+slope*((t-lo)/(hi-lo))+Math.max(0,c[1]-c[0]-slope/3,c[2]-c[0]-2*slope/3)-projected;
}

export function pushShear(o,s,{center,f}) {
  const map=v=>f.map(row=>dot(row,v));
  const transpose=f[0].map((_,i)=>f.map(row=>row[i]));
  return {origin:plus(center,map(sub(s.origin,o.center))),coordinate:Array.from(factorSystem(transpose)(s.coordinate)),
    velocity:s.velocity.map(map)};
}

export function carryRemainder(o,drift,record,amplitude=1) {
  const r=o.remainder,{f}=drift,transpose=f[0].map((_,i)=>f.map(row=>row[i]));
  const inverseT=factorSystem(transpose);
  const g=r.gradient.map(row=>Array.from(inverseT(row)));
  const newGradient=f.map(row=>axes.map((_,j)=>row.reduce((v,w,k)=>v+w*g[k][j],0)));
  const v=plus(r.velocity,r.gradient.map(row=>dot(row,sub(o.center,r.center))));
  const shear=pushShear(o,r.s,drift);
  shear.velocity=shear.velocity.map(c=>scale(c,amplitude));
  return {...record,velocity:plus(record.velocity,f.map(row=>dot(row,v)),-amplitude),
    gradient:record.gradient.map((row,i)=>plus(row,newGradient[i],-amplitude)),shear};
}

function linearize(record,tolerance,positionTolerance,limit,probes,ignoreVelocity) {
  const {owner,base,affine,s}=record;
  if(!s) return {regions:[{parts:owner.shapes.map(shape=>mesh(shape,p=>p)),velocity:base(owner.center),
    velocityOrigin:owner.center,gradient:affine}],velocityError:0,positionError:0};
  const depths=owner.shapes.flatMap(shape=>shape.vertices.map(p=>depth(s,p)));
  const regions=[],queue=[{shapes:owner.shapes,lo:Math.min(...depths),hi:Math.max(...depths)}];
  let velocityError=0,positionError=0;
  while(queue.length) {
    const {shapes,lo,hi}=queue.pop(),w=hi-lo;
    if(!(w>0)) throw RangeError('Curved material reached coordinate precision.');
    const d=restrict(s.displacement,lo,hi),c=restrict(s.velocity,lo,hi);
    const offset=p=>lerp(d[0],d[3],(depth(s,p)-lo)/w);
    const moved=shapes.map(shape=>mesh(shape,p=>plus(p,offset(p))));
    const o=volumeOwner({id:owner.id,parts:moved,density:owner.density},true,owner.density,0);
    // The approximating shear also preserves the material coordinate.
    // Extract the exact affine secant before projecting. Constant boosts
    // then contribute no quadrature error to the small retained remainder.
    const residual=c.map((v,i)=>sub(v,lerp(c[0],c[3],i/3)));
    const curvature=Math.max(...residual.map(length)),slope=scale(sub(c[3],c[0]),1/w);
    const q=curvature ? massProjection(o,s,lo,hi,residual) : new Array(o.modes.length).fill(0);
    const g=gradient(o,q),correction=p=>plus(q.slice(0,3),g.map(row=>dot(row,sub(p,o.center))));
    const geometricError=departure(d);
    const linearError=curvature ? Math.max(...o.shapes.flatMap(shape=>shape.vertices.map(p=>length(correction(p))))) : 0;
    const speedError=ignoreVelocity ? 0 : curvature+linearError+geometricError*Math.hypot(...affine.flat());
    let wanted=tolerance;
    for(const p of probes) {
      const t=depth(s,p.point),ref=sub(p.point,value(s.displacement,t));
      if(lo<=t && t<=hi && shapes.some(shape=>contains(shape,ref))) wanted=Math.min(wanted,p.tolerance);
    }
    if(speedError>wanted || geometricError>positionTolerance) {
      const mid=(lo+hi)/2;
      if(!(lo<mid && mid<hi)) throw RangeError('Curved material reached coordinate precision.');
      const n=s.coordinate,plane={points:[plus(s.origin,n,mid/dot(n,n))],normal:scale(n,1/length(n))};
      const parts=cutGroup(shapes,plane);
      if(regions.length+queue.length+parts.length>limit) throw RangeError('Curved material exceeds the available motion regions at the requested precision.');
      for(const part of parts) {
        const t=depth(s,part[0].middle);
        queue.push({shapes:part,lo:t<=mid ? lo : mid,hi:t<=mid ? mid : hi});
      }
      continue;
    }
    velocityError=Math.max(velocityError,speedError); positionError=Math.max(positionError,geometricError);
    const secant=lerp(c[0],c[3],(depth(s,o.center)-lo)/w);
    const region={parts:moved,velocityOrigin:o.center,velocity:plus(plus(base(o.center),secant),q.slice(0,3)),
      gradient:affine.map((row,i)=>plus(plus(row,g[i]),s.coordinate,slope[i]))};
    if(!ignoreVelocity && curvature>0) {
      const chart={origin:plus(s.origin,s.coordinate,lo/dot(s.coordinate,s.coordinate)),
        coordinate:scale(s.coordinate,1/w),velocity:residual};
      region[incomingRemainder]={s:chart,center:o.center,velocity:q.slice(0,3),gradient:g,bound:speedError};
    }
    regions.push(region);
  }
  return {regions,velocityError,positionError};
}

export function hasShear(setup) {
  return setup.water?.some(body=>(body.regions ?? [body]).some(r=>r.shear!==undefined));
}

export function compileShearState(setup,compileAffine) {
  const {density=1000,regionLimit=32}=setup;
  if(!Number.isSafeInteger(regionLimit) || regionLimit<1) throw RangeError('Expected a positive region limit.');
  const bodies=setup.water.map(body=>{
    if(body.regions && body.parts) throw RangeError('Water needs occupied parts or retained motion regions.');
    return (body.regions ?? [body]).map(r=>readRegion({...r,id:body.id,density:body.density,center:body.center,axes:body.axes},density));
  });
  function prepare(tolerance,positionTolerance,probes,motions) {
    let velocityError=0,positionError=0;
    const water=setup.water.map((body,i)=>{
      if(!bodies[i].some(r=>r.s)) return body;
      const regions=[];
      for(const [j,r] of bodies[i].entries()) {
        const room=regionLimit-regions.length-(bodies[i].length-j-1);
        if(room<1) throw RangeError('Curved material exceeds the available motion regions.');
        const q=linearize(r,tolerance,positionTolerance,room,probes,motions?.has(body.id));
        regions.push(...q.regions); velocityError=Math.max(velocityError,q.velocityError); positionError=Math.max(positionError,q.positionError);
      }
      return {id:body.id,density:body.density,regions};
    });
    return {water,velocityError,positionError};
  }
  const volumes=new Map();
  function amount(id,v) {
    if(volumes.has(id)) throw RangeError('Duplicate material owner.');
    volumes.set(id,v);
  }
  bodies.forEach((records,i)=>amount(setup.water[i].id,records.reduce((v,r)=>v+r.owner.volume,0)));
  const solids=(setup.solids ?? []).map(input=>volumeOwner(input,false,density,0));
  for(const o of solids) amount(o.id,o.volume);
  if(!(setup.radius>0 && Number.isFinite(setup.radius) && typeof setup.relaxationTime==='number' && setup.relaxationTime>0 &&
    density>0 && Number.isFinite(density))) throw RangeError('Invalid volume material parameters.');
  let coarse,boundary;
  function coarseLaw() { return coarse ??= compileAffine({...setup,water:prepare(Infinity,Infinity,[]).water}); }
  function velocityAt(p) {
    if(!valid(p)) throw RangeError('Expected a finite three-dimensional query.');
    for(const records of bodies) for(const {owner,base,s} of records) {
      const t=s ? depth(s,p) : 0;
      if(s && (t< -1e-14 || t>1+1e-14)) continue;
      const x=s ? sub(p,value(s.displacement,t)) : p;
      if(owner.shapes.some(piece=>contains(piece,x))) return s ? plus(base(p),value(s.velocity,t)) : base(p);
    }
    return null;
  }
  // An isolated amount with zero pair resistance and uniform acceleration
  // minimizes inertia at its incoming material-label velocity plus h*g.
  // Transverse displacement leaves the label coordinate fixed for all h.
  const single=bodies.length===1 && bodies[0].length===1 ? bodies[0][0] : null;
  const alone=solids.length ? null : single;
  const free=alone?.s && setup.relaxationTime===Infinity && alone.affine.every(row=>row.every(v=>v===0));
  let curvedProjection;
  const bent=occupiedChart(single);
  const separated=bent && solids.length && separateChart(bent,solids,()=>compileAffine({...setup,water:[]}));
  function driftChart(h,velocity,controls,shift,projection) {
    const body=setup.water[0],r=(body.regions ?? [body])[0],s=alone.s;
    if(!valid(shift) || !valid(velocity)) throw RangeError('Shear transport exceeds the finite position range.');
    const next={...r,velocity,shear:{origin:plus(s.origin,shift),coordinate:s.coordinate,velocity:controls,
      displacement:s.displacement.map((d,i)=>plus(d,controls[i],h))}};
    // All affine shear is now in the four controls.
    delete next.gradient; delete next.angularVelocity; delete next.velocityOrigin;
    const water=body.regions ? {...body,regions:[next]} : next;
    water.center=plus(body.center ?? zero(),shift);
    return {status:'carried',water:[water],solids:[],projection};
  }
  function freeStep(method,h,options) {
    const {owner,s}=alone,body=setup.water[0];
    const g=options.acceleration ?? zero(),v=alone.base(owner.center);
    const projection=coarseLaw().project(h,options);
    if(projection.status!=='projected') return projection;
    const center=plus(owner.center,massProjection(owner,s,0,1,s.displacement).slice(0,3));
    const mean=plus(plus(v,massProjection(owner,s,0,1,s.velocity).slice(0,3)),g,h);
    const motion=projection.responses.get(body.id);
    delete motion.gradient; delete motion.angularVelocity;
    Object.assign(motion,{center,velocity:mean,shear:s,velocityAt:p=>{
      const u=velocityAt(p); return u && plus(u,g,h);
    }});
    projection.velocityErrorAt=p=>velocityAt(p) ? 0 : null;
    projection.incomingCurveSpeedBound=projection.incomingCurvePositionBound=0;
    projection.exactShearTransport=true;
    if(method==='project') return projection;
    const shift=plus(scale(v,h),g,h*h/2);
    return driftChart(h,plus(v,g,h),s.velocity,shift,projection);
  }

  // A solved curve plus an affine field can also lie in this family.
  // An affine derivative b ⊗ n changes only along the same coordinate.
  // Absorb it in the four controls and drift the solved field at all
  // labels. A transverse or compressive derivative uses the general map.
  function solvedShearDrift(h,options) {
    if(!alone || options.motions?.size) return null;
    const q=prepare(Infinity,h*(options.speedTolerance ?? .01),[],options.motions),regions=q.water[0].regions;
    if(regions.length!==1 || !regions[0][incomingRemainder]) return null;
    const projection=compileAffine({...setup,water:q.water}).project(h,options);
    if(projection.status!=='projected' || projection.solvedCurveModes!==1) return null;
    const {s,owner}=alone,r=projection.responses.get(setup.water[0].id),a=r.curveAmplitude;
    if(r.regions || a===undefined) return null;
    const p=regions[0][incomingRemainder],n=s.coordinate,n2=dot(n,n);
    const g=r.gradient.map((row,i)=>plus(row,p.gradient[i],-a));
    let b=g.map(row=>dot(row,n)/n2);
    b=plus(b,n,-dot(b,n)/n2);
    const error=owner.length*Math.hypot(...g.flatMap((row,i)=>sub(row,scale(n,b[i]))));
    const size=Math.max(...s.velocity.map(length))*Math.abs(a)+owner.length*Math.hypot(...r.gradient.flat());
    if(error>512*Number.EPSILON*size) return null;
    const v=sub(r.affineVelocityAt(s.origin),scale(plus(p.velocity,p.gradient.map(row=>dot(row,sub(s.origin,p.center)))),a));
    const t0=depth(p.s,s.origin),t1=t0+dot(p.s.coordinate,n)/n2;
    const controls=restrict(p.s.velocity,t0,t1).map((c,i)=>plus(scale(c,a),b,i/3)),acc=options.acceleration ?? zero();
    const shift=plus(scale(v,h),acc,-.5*h*h);
    Object.assign(projection,{exactShearTransport:true,incomingCurvePositionBound:q.positionError,incomingCurveSpeedBound:q.velocityError});
    return driftChart(h,v,controls,shift,projection);
  }

  function evaluate(method,h,options={}) {
    const tolerance=options.speedTolerance ?? .01,probes=options.velocityProbes ?? [];
    if(!(h>0 && Number.isFinite(h) && Number.isFinite(tolerance) && tolerance>=0)) throw RangeError('Expected finite material duration and speed tolerance.');
    if(!Array.isArray(probes) || probes.some(p=>!p || !valid(p.point) || !(p.tolerance>=0 && Number.isFinite(p.tolerance))))
      throw RangeError('Invalid velocity probe for curved material.');
    if(free && !options.motions?.size) return freeStep(method,h,options);
    function run(q) {
      const law=compileAffine({...setup,water:q.water}),result=law[method](h,options);
      const projection=result.projection ?? result;
      projection.incomingCurveSpeedBound=q.velocityError;
      projection.incomingCurvePositionBound=q.positionError;
      if(result.unchanged) return {...result,unchanged:false,water:q.water,solids:setup.solids ?? []};
      return result;
    }
    let chartIssue;
    if(bent && !options.motions?.has(single.owner.id)) {
      try {
        if(curvedProjection===undefined) curvedProjection=chartProjection(bent,setup);
        if(curvedProjection && (alone || separated) && (!alone || !options.motions?.size)) {
          const result=curvedProjection(method,h,options);
          if(result.status==='unresolved') chartIssue=result;
          else {
            if(alone) return result;
            const combined=separated(method,h,options,result);
            if(combined?.status==='unresolved') chartIssue=combined;
            else if(combined) return combined;
          }
        }
        if(curvedProjection && solids.length===1) {
          const result=curvedProjection.withSolid(method,h,options,solids[0]);
          if(result?.status==='unresolved') chartIssue=result;
          else if(result) return result;
        }
      } catch(e) { if(!(e instanceof RangeError)) throw e; chartIssue={status:'unresolved',reason:e.message}; }
    }
    try {
      if(method==='step' && alone) { const drift=solvedShearDrift(h,options); if(drift) return drift; }
      if(method==='project') {
        try {
          const q=prepare(Infinity,h*tolerance,[],options.motions),result=run(q);
          if(result.status==='projected' || q.velocityError===0) return result;
        } catch(e) { if(!(e instanceof RangeError)) throw e; }
      }
      const result=run(prepare(tolerance,h*tolerance,probes,options.motions));
      return result.status==='unresolved' && !result.projection && chartIssue?.projection ?
        {...chartIssue,regionReason:result.reason} : result;
    }
    catch(e) {
      if(!(e instanceof RangeError)) throw e;
      return chartIssue ? {...chartIssue,regionReason:e.message} : {status:'unresolved',reason:e.message};
    }
  }
  return {volumes,velocityAt,
    get boundary() { return boundary ??= volumeBoundary(bodies.flat()); },
    sectionPairForce:setup.relaxationTime===Infinity ? (p,n)=>coarseLaw().sectionPairForce(p,n) : ()=>({status:'unresolved',reason:'pair work on curved incoming material has no section reduction'}),
    project:(h,o)=>evaluate('project',h,o),step:(h,o)=>evaluate('step',h,o)};
}
