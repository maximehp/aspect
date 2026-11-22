// Frozen-geometry velocity and impulse step of the 3D material. The
// quadratic objective includes inertia and the finite-range pair term;
// impermeability is an inequality in that same minimization.
import { pairStrength } from './exchange-law.js';
import { normalizeVolumeGeometry } from './volume-authoring.js';
import { axes, bisectBlock, extensionMetric, volumeBlock } from './volume-moments.js';
import { affineResponse, modeAt, motionCoordinates, pairDomain, supportOf, volumeContact } from './volume-domain.js';
import { materialResponse, motionDomains, sameField } from './volume-regions.js';
import { contains, cross, dot, length, plus, scale, sub } from './geometry.js';
import { inner, projectVolume } from './volume-projection.js';
import { labelHalves, pairBlock, sourceWork } from './volume-source-work.js';
import { finerProbeBound, pointError, probeLimits, waterTraces } from './volume-observations.js';
import { equilibriumPressure } from './volume-equilibrium.js';
import { recoverSectionShear } from './volume-section-shear.js';
import { sectionPairWork } from './volume-sections.js';
import { convexSupport } from './volume-support.js';
import { curveSystem } from './volume-curve-system.js';
import { carryRemainder, compileShearState, hasShear, normalRemainderUpper, remainderVelocity } from './volume-shear.js';
import { carryVolumes } from './volume-carry.js';
import { radialBoxMetric, radialCurveMetric } from './volume-displacement.js';
import { displacementDomain, measureFiber, sectorMetric } from './volume-fiber.js';
import { factorSystem } from './section-linear.js';
import { volumeBoundary } from './volume-boundary.js';

const zero=()=>[0,0,0];

// Inertia already achieves the minimum when the preferred field is
// admissible and all accessible pairs have zero relative extension.
function inertialProjection(owners,links,contacts,physical,hasPairs,refinable) {
  if(hasPairs && owners.some((o,i)=>o.water && physical[i].slice(6).some(v=>v!==0))) return null;
  const responses=new Map(owners.map((o,i)=>[o.id,affineResponse(o,physical[i])]));
  if(hasPairs && links.some(([a,b])=>!sameField(responses.get(a),responses.get(b)))) return null;
  for(const c of contacts) {
    const a=responses.get(c.left), b=responses.get(c.right);
    if(c.limit>=0 && sameField(a,b)) continue;
    if(dot(sub(a.velocityAt(c.point),b.velocityAt(c.point)),c.normal)>c.limit) return null;
  }
  return {...unforcedResponse(owners,responses,refinable),inertial:true};
}

function unforcedResponse(owners,responses,refinable) {
  const shares=new Map(),bounds=new Map();
  for(const o of owners) {
    const r=responses.get(o.id);
    delete r.intercept;
    Object.assign(r,{pairImpulse:zero(),normalImpulse:zero(),pairAngularImpulse:zero(),normalAngularImpulse:zero()});
    if(o.free) bounds.set(o.id,0);
    for(const part of o.shares.values()) shares.set(part,part===o ? r : {...r,center:[...part.center],volume:part.volume,
      mass:part.mass,velocity:r.velocityAt(part.center),fieldImpulse:zero(),fieldAngularImpulse:zero()});
  }
  return {status:'projected',responses,shares,contacts:[],speedRmsBound:0,ownerSpeedRmsBounds:bounds,
    refinementBounds:refinable ? new Map(bounds) : undefined,fullBlocks:0,radialBlocks:0,angularSectors:0,sourceIntegrals:0,boundedSourceBlocks:0,normalVelocityResidual:0,fiberIntegrals:0,partialBlocks:0,splits:0};
}

function restProjection(owners,contacts,gravity,h,witness,refinable,incoming) {
  const responses=new Map(owners.map(o=>[o.id,affineResponse(o,incoming[o.id])]));
  const result=unforcedResponse(owners,responses,refinable);
  const error=h*witness.dualError;
  result.speedRmsBound=error/Math.sqrt(witness.mobileMass);
  result.equilibrium=true;
  for(const [i,c] of contacts.entries()) {
    const impulse=h*witness.weights[i];
    if(!impulse) continue;
    const {left,right,leftMaterial,rightMaterial,point,normal}=c;
    result.contacts.push({left,right,leftMaterial,rightMaterial,point:[...point],normal:[...normal],impulse});
    for(const [id,label,sign] of [[left,leftMaterial,-1],[right,rightMaterial,1]]) {
      const o=owners[id],part=o.shares.get(label),force=scale(normal,impulse*sign);
      const targets=[responses.get(id)];
      if(part!==o) targets.push(result.shares.get(part));
      for(const r of targets) {
        r.normalImpulse=plus(r.normalImpulse,force);
        r.normalAngularImpulse=plus(r.normalAngularImpulse,cross(sub(point,r.center),force));
      }
    }
  }
  for(const o of owners) if(o.free) {
    const bound=error/Math.sqrt(o.mass);
    result.ownerSpeedRmsBounds.set(o.id,bound);
    result.refinementBounds?.set(o.id,bound);
    for(const part of o.shares.values()) if(part!==o) {
      const r=result.shares.get(part);
      r.fieldImpulse=sub(scale(gravity,-h*part.mass),r.normalImpulse);
      r.fieldAngularImpulse=scale(r.normalAngularImpulse,-1);
    }
  }
  return result;
}

// The visible-pair metric is bounded in positive-semidefinite order by
// integrating over all pairs within range. This remains true at a reentrant
// corner where only some chords pass entirely through occupied material.
function upperMetric(block,matrix) {
  const columns=block.forms.filter(f=>f.column>=0).map(f=>f.column);
  let trace=0, scaleTrace=0;
  for(const o of new Set([block.A,block.B])) if(o.free) {
    if(!o.inverseInertia) {
      const solve=factorSystem(o.inertia);
      o.inverseInertia=o.modes.map((_,i)=>solve(o.modes.map((__,j)=>Number(i===j))));
    }
    const start=columns.indexOf(o.offset);
    o.inverseInertia.forEach((row,i)=>row.forEach((x,j)=>{
      const v=x*matrix[start+i][start+j];
      trace+=v; scaleTrace+=Math.abs(v);
    }));
  }
  const roundoff=Number.EPSILON*(2+columns.length**2);
  return {massTrace:Math.max(0,trace)+roundoff*scaleTrace,remainder(motion) {
    let energy=0,magnitude=0;
    for(let i=0;i<columns.length;i++) for(let j=0;j<columns.length;j++) {
      const term=motion[columns[i]]*matrix[i][j]*motion[columns[j]];
      energy+=term; magnitude+=Math.abs(term);
    }
    return Math.max(0,energy)+roundoff*magnitude;
  }};
}

function compileSpace({water,solids=[],radius,relaxationTime,density=1000,regionLimit=32},enrich,motions,profile) {
  if(!(water?.length || solids.length) || !(radius>0 && Number.isFinite(radius) && typeof relaxationTime==='number' && relaxationTime>0 && density>0 && Number.isFinite(density)))
    throw RangeError('Supply occupied water, a finite interaction radius and a positive relaxation time and density.');
  const coefficient=pairStrength(density,radius,relaxationTime);
  const {owners,size,topology,groups,refinable,capProfileIndicator,limitedProfiles}=motionDomains(water,solids,density,regionLimit,enrich,motions,coefficient ? radius : 0,profile);
  const canRefine=refinable.size>0;
  const {parts}=topology;
  const touching=topology.contacts.map(c=>{
    if(!owners[c.left].remainder && !owners[c.right].remainder) return c;
    const upper=normalRemainderUpper(owners[c.left],c.point,c.normal)+normalRemainderUpper(owners[c.right],c.point,scale(c.normal,-1));
    return {...c,limit:c.limit-Math.max(0,upper)};
  });
  let metric,assemblyError,restGravity,restWitness;
  const adjacent=new Map();
  for(const p of parts) for(const q of p.adjacent) if(p.owner.id<q.owner.id)
    adjacent.set(p.owner.id*owners.length+q.owner.id,[p.owner.id,q.owner.id]);
  const connectedPairs=[...adjacent.values()];
  const attached=owners.map(()=>[]);
  for(const [a,b] of connectedPairs) { attached[a].push(b); attached[b].push(a); }
  const fixed=new Set(owners.filter(o=>!o.free).map(o=>o.id));
  for(const id of fixed) for(const other of attached[id]) fixed.add(other);
  const accelerating=new Set(owners.filter(o=>!fixed.has(o.id)).map(o=>o.id));
  const mobileMass=owners.reduce((m,o)=>m+(o.free ? o.mass : 0),0);
  const neighbors=new Map(owners.map(o=>[o.id,new Set()]));
  const measurements=sourceWork(size,radius);
  let uncertain=[], fullBlocks=0, radialBlocks=0, angularSectors=0, fiberIntegrals=0;
  const hasCurves=coefficient && owners.some(o=>o.remainder);
  const stored=hasCurves ? curveSystem(owners,size) : null,missingCurves=new Set();
  let curvePairBlocks=0;
  function missedCurve(block) {
    for(const o of [block.A,block.B]) if(o.remainder) missingCurves.add(o);
  }
  function integrateCurve(block) {
    const {A,B}=block;
    if(!A.remainder && !B.remainder) return;
    const load=A.shares.size===1 && B.shares.size===1 ? radialCurveMetric(block,radius) : null;
    if(!load) { missedCurve(block); return; }
    stored.add(block,load);
    curvePairBlocks++;
  }
  function addPhysical(block,local) {
    const {forms,probe}=block,n=forms.length-(probe ? 6 : 0);
    for(let i=0;i<n;i++) for(let j=0;j<n;j++) metric[forms[i].column][forms[j].column]+=local[i][j];
  }
  function addMetric(block,local,extent) {
    addPhysical(block,local);
    measurements.add(block,local,extent);
  }
  function includeFiber(block,region,lo,hi,previous) {
    const fiber=measureFiber(region,lo,hi,previous);
    if(!fiber) return;
    if(fiber.delta) { addMetric(block,fiber.delta); fiberIntegrals++; }
    if(fiber.partial) uncertain.push({...block,fiber});
  }
  function include(block) {
    const {a,b,domain,forms,weight}=block;
    const proof=supportOf(a,b,domain,radius,block.accessible);
    if(proof.status==='empty') return;
    if(block.A!==block.B) {
      neighbors.get(block.A.id).add(block.B.id);
      neighbors.get(block.B.id).add(block.A.id);
    }
    let local;
    if(proof.status==='full') { local=extensionMetric(forms,a,b,weight); fullBlocks++; }
    else {
      if(!proof.accessible) {
        missedCurve(block);
        uncertain.push({...block,bound:upperMetric(block,radialBoxMetric(block,radius,true))});
        return;
      }
      local=radialBoxMetric(block,radius);
      if(!local) {
        const region=displacementDomain(block,radius);
        const angular=sectorMetric(region);
        if(angular) { local=angular.metric; angularSectors+=angular.sectors; }
        else { missedCurve(block); includeFiber(block,region,region.lo,region.hi); return; }
      }
      radialBlocks++;
    }
    integrateCurve(block);
    addMetric(block,local,proof.status);
  }
  // Visibility depends on the occupied set. All water fields may lie on
  // the chord, together with the solid at its endpoint. Cache that union
  // once even when its constituent regions carry different velocities.
  const pathGroups=new Map();
  function reachable(left,right) {
    const solid=left.owner.water ? (right.owner.water ? null : right.owner) : left.owner;
    let groups=pathGroups.get(solid);
    if(!groups) { groups=new Map(); pathGroups.set(solid,groups); }
    let group=groups.get(left.shape);
    if(!group) {
      const domain=pairDomain(left,right);
      if(!domain) return null;
      group={occupied:domain.occupied};
      for(const shape of group.occupied) groups.set(shape,group);
    }
    if(groups.get(right.shape)!==group) return null;
    return {get same() { return left===right || (group.convex ??= Boolean(convexSupport(group.occupied))); },
      interface:left.interfaces.get(right),occupied:group.occupied,left:left.shape,right:right.shape};
  }
  function sectionPairForce(point,normal,responses) {
    return sectionPairWork(parts,reachable,point,normal,radius,coefficient,responses);
  }
  function assemble() {
    if(assemblyError) throw assemblyError;
    if(metric) return;
    metric=Array.from({length:size},()=>new Float64Array(size));
    try {
      if(coefficient) for(const {shape,block,owner} of parts) {
        block.material=shape.material;
        if(shape.material===undefined) block.slices=shape.sources.map(s=>({
          ...volumeBlock(s.hull.map(f=>f.points),owner.center,owner.length),material:s.material}));
      }
      if(coefficient) for(let i=0;i<parts.length;i++) for(let j=i;j<parts.length;j++) {
        const left=parts[i],right=parts[j], A=left.owner,B=right.owner;
        if(!A.water && !B.water) continue;
        const domain=reachable(left,right);
        if(domain) include(pairBlock(left.block,right.block,A,B,domain,i===j ? .5 : 1));
      }
    } catch(error) {
      assemblyError=error;
      throw error;
    }
  }

  function project(seconds,{motions=new Map(),acceleration=[0,0,0],speedTolerance=.01,maxSplits=128,velocityProbes=[]}={},contacts=touching) {
    if(!(seconds>0 && Number.isFinite(seconds) && speedTolerance>=0 && Number.isFinite(speedTolerance) &&
      Number.isSafeInteger(maxSplits) && maxSplits>=0 && acceleration.length===3 && acceleration.every(Number.isFinite)))
      throw RangeError('Expected finite duration, acceleration, material speed tolerance and split budget.');
    const limits=probeLimits(owners,velocityProbes,speedTolerance);
    const overrides=new Map();
    for(const [id,input] of motions) {
      const members=groups.get(id);
      if(!members) throw RangeError('Unknown material motion owner.');
      if(!members[0].water) overrides.set(members[0],input);
    }
    const amount=seconds*coefficient;
    if(!Number.isFinite(amount)) throw RangeError('Interaction impulse is outside the available range.');
    const incoming=owners.map(o=>overrides.has(o) ? motionCoordinates(o,overrides.get(o)) : o.incoming);
    const physical=owners.map(o=>{
      const q=[...incoming[o.id]];
      if(o.free) for(let i=0;i<3;i++) q[i]+=seconds*acceleration[i];
      if(!q.every(Number.isFinite)) throw RangeError('Material acceleration exceeds the finite velocity range.');
      return q;
    });
    const inertial=!hasCurves && inertialProjection(owners,connectedPairs,contacts,physical,coefficient!==0,canRefine && contacts===touching);
    if(inertial) return inertial;
    if(!hasCurves && contacts===touching && incoming.every(q=>q.slice(3).every(v=>v===0)) &&
        connectedPairs.every(([a,b])=>incoming[a].slice(0,3).every((v,i)=>v===incoming[b][i])) &&
        contacts.every(c=>dot(c.normal,sub(incoming[c.left].slice(0,3),incoming[c.right].slice(0,3)))<=c.limit)) {
      if(!restGravity || acceleration.some((v,k)=>v!==restGravity[k])) {
        restWitness=equilibriumPressure(owners,topology,acceleration);
        restGravity=[...acceleration];
      }
      if(restWitness && owners.every(o=>!o.free || seconds*restWitness.dualError<=limits[o.id]*Math.sqrt(o.mass)))
        return restProjection(owners,contacts,acceleration,seconds,restWitness,canRefine,incoming);
    }
    try { assemble(); }
    catch(error) { if(error instanceof RangeError) return {status:'unresolved',reason:error.message}; throw error; }
    // A remote pool's mass must not relax a local speed tolerance. Strong
    // convexity bounds the total squared correction in each coupled group.
    // Each free owner's mass then gives a bound on its own RMS correction.
    const links=new Map([...neighbors].map(([id,set])=>[id,new Set(set)]));
    for(const c of contacts) { links.get(c.left).add(c.right); links.get(c.right).add(c.left); }
    const group=new Map();
    for(const o of owners) if(!group.has(o.id)) {
      const queue=[o.id]; group.set(o.id,o.id);
      for(const id of queue) for(const next of links.get(id)) if(!group.has(next)) {
        group.set(next,o.id); queue.push(next);
      }
    }
    const minimumMass=new Map(), minimumDensity=new Map(), allowedError=new Map();
    for(const o of owners) if(o.free) {
      const key=group.get(o.id);
      allowedError.set(key,Math.min(allowedError.get(key) ?? Infinity,limits[o.id]*Math.sqrt(o.mass)));
      minimumMass.set(key,Math.min(minimumMass.get(key) ?? Infinity,o.mass));
      minimumDensity.set(key,Math.min(minimumDensity.get(key) ?? Infinity,o.density));
    }
    // Common rigid motion is an exact null direction of both terms. Work
    // in each connected group's frame so a distant motion has no effect on
    // the precision available for an interaction here.
    const frames=new Map();
    const rigid=owners.map((o,i)=>{
      const key=group.get(o.id);
      if(!frames.has(key)) frames.set(key,{c:o.center,v:physical[i].slice(0,3),w:scale(physical[i].slice(3,6),1/o.length)});
      const {c,v,w}=frames.get(key);
      return motionCoordinates(o,{velocity:plus(v,cross(w,sub(o.center,c))),angularVelocity:w});
    });
    const preferred=Float64Array.from(physical.flatMap((q,i)=>q.map((x,j)=>x-rigid[i][j])));
    let splits=0;
    for(;;) {
      let solved;
      try {
        solved=stored ? stored.solve(contacts,metric,preferred,amount,!uncertain.length && !missingCurves.size)
          : projectVolume(owners,contacts,metric,preferred,amount);
      }
      catch(e) { if(e instanceof RangeError) return {status:'unresolved',reason:e.message}; throw e; }
      const {result,lambda,curveLoad,amplitudes}=solved;
      const remainder=uncertain.map(b=>(b.fiber ?? b.bound).remainder(result));
      const omitted=new Map(), residual=new Map(), errors=new Map();
      uncertain.forEach((b,i)=>{
        const key=group.get(b.A.id), e=remainder[i];
        omitted.set(key,(omitted.get(key) ?? 0)+e);
        const force=e ? Math.sqrt(e*((b.fiber ?? b.bound)?.massTrace ?? Infinity)) : 0;
        residual.set(key,(residual.get(key) ?? 0)+force);
      });
      for(const [key,e] of omitted) {
        // Strong monotonicity also bounds the velocity change by the
        // omitted gradient in the dual mass norm. Integrating rr^T over
        // the entire radius gives a second, geometry-independent bound.
        const wholeBall=2*seconds*density/(relaxationTime*minimumDensity.get(key));
        const massError=Math.min(Math.sqrt(amount*e*Math.min(1,wholeBall)),amount*residual.get(key));
        errors.set(key,massError);
      }
      // Dropping mixed work over any subset of occupied chords has
      // operator norm at most that of the whole ball in the mass norm.
      // R is nonzero only on the participating curved water owners.
      const curveErrors=new Map();
      for(const o of missingCurves) {
        const key=group.get(o.id);
        curveErrors.set(key,Math.hypot(curveErrors.get(key) ?? 0,Math.sqrt(o.mass)*o.remainder.bound));
      }
      for(const [key,norm] of curveErrors) {
        const bound=2*seconds*density/(relaxationTime*minimumDensity.get(key))*norm;
        curveErrors.set(key,bound); errors.set(key,(errors.get(key) ?? 0)+bound);
      }
      const speedRmsBound=Math.hypot(...errors.values())/Math.sqrt(mobileMass);
      const ownerSpeedRmsBounds=new Map(owners.filter(o=>o.free).map(o=>
        [o.id,(errors.get(group.get(o.id)) ?? 0)/Math.sqrt(o.mass)]));
      const maxOwnerBound=Math.max(...ownerSpeedRmsBounds.values());
      if([...errors].every(([key,error])=>error<=allowedError.get(key))) {
        let refinementBounds;
        if(canRefine && contacts===touching) {
          // A feasible field's distance to the minimizer in any nested
          // space is bounded by the norm of its unrestricted first variation.
          // The pair integral supplies an operator bound on any perturbation.
          const affected=new Set([...refinable].map(o=>group.get(o.id)));
          const curveNorm=new Map(),curveChange=new Map();
          for(const o of owners) if(o.remainder) {
            const key=group.get(o.id);
            const a=amplitudes?.get(o) ?? 1,norm=Math.sqrt(o.mass)*o.remainder.bound;
            curveNorm.set(key,Math.hypot(curveNorm.get(key) ?? 0,a*norm));
            curveChange.set(key,Math.hypot(curveChange.get(key) ?? 0,(a-1)*norm));
          }
          const inertia=new Map(),energy=new Map(omitted);
          for(const o of owners) {
            const key=group.get(o.id);
            if(!affected.has(key)) continue;
            const delta=o.modes.map((_,i)=>result[o.offset+i]-preferred[o.offset+i]);
            let d=0,k=0;
            if(o.free) o.inertia.forEach((row,i)=>row.forEach((v,j)=>{
              const term=delta[i]*v*delta[j];
              d+=term+Math.abs(term)*Number.EPSILON*2*delta.length**2;
            }));
            if(amount) for(let i=o.offset;i<o.offset+o.modes.length;i++) for(let j=0;j<size;j++) {
              const term=result[i]*metric[i][j]*result[j];
              k+=term+Math.abs(term)*Number.EPSILON*2*size**2;
            }
            inertia.set(key,(inertia.get(key) ?? 0)+d);
            energy.set(key,(energy.get(key) ?? 0)+k);
          }
          refinementBounds=new Map(owners.filter(o=>o.free).map(o=>{
            const key=group.get(o.id);
            if(!affected.has(key)) return [o.id,ownerSpeedRmsBounds.get(o.id)];
            const d=Math.max(0,inertia.get(key)),e=amount*Math.max(0,energy.get(key));
            const operator=2*seconds*density/(relaxationTime*minimumDensity.get(key));
            const massBound=Math.min(Math.sqrt(d+e),Math.sqrt(d)+Math.sqrt(operator*e));
            return [o.id,(massBound+(curveChange.get(key) ?? 0)+operator*(curveNorm.get(key) ?? 0))/Math.sqrt(o.mass)];
          }));
        }
        const responses=new Map(), shares=new Map();
        const errorsByShare=measurements.boundedBlocks ? measurements.bounds(new Map(owners.map(o=>
          [o,affineResponse(o,result.slice(o.offset,o.offset+o.modes.length)).velocityAt])),amount) : new Map();
        for(const [k,o] of owners.entries()) {
          const q=o.modes.map((_,i)=>result[o.offset+i]+rigid[k][i]);
          const pair=o.modes.map((_,i)=>-amount*(inner(metric[o.offset+i],result)+(curveLoad?.[o.offset+i] ?? 0)));
          const normal=o.modes.map((_,i)=>-contacts.reduce((s,c,j)=>s+lambda[j]*c.row[o.offset+i],0));
          const response={...affineResponse(o,q),pairImpulse:pair.slice(0,3),normalImpulse:normal.slice(0,3),
            pairAngularImpulse:scale(pair.slice(3,6),o.length),normalAngularImpulse:scale(normal.slice(3,6),o.length)};
          responses.set(o.id,response);
          if(o.shares.size===1) { shares.set(o,response); continue; }
          const delta=o.modes.map((_,j)=>result[o.offset+j]-preferred[o.offset+j]);
          const deltaGradient=axes.map((_,r)=>axes.map((_,c)=>o.modes.reduce((s,m,j)=>s+m[c+1][r]*delta[j],0)/o.length));
          for(const [label,share] of o.shares) {
            const offset=sub(share.center,o.center);
            const dv=o.modes.reduce((v,m,i)=>plus(v,modeAt(o,m,share.center),delta[i]),zero());
            const dq=motionCoordinates(share,{velocity:dv,gradient:deltaGradient});
            const momentum=share.inertia.slice(0,6).map(row=>inner(row,dq));
            const pair=share.pairRows?.map(row=>-amount*inner(row,result)) ?? [0,0,0,0,0,0];
            const pairImpulse=pair.slice(0,3);
            const pairAngularImpulse=sub(scale(pair.slice(3),o.length),cross(offset,pairImpulse));
            let normalImpulse=zero(),normalAngularImpulse=zero();
            for(const [i,c] of contacts.entries()) if(lambda[i]) {
              const sign=c.left===o.id && c.leftMaterial===label ? -1 : Number(c.right===o.id && c.rightMaterial===label);
              if(!sign) continue;
              const impulse=scale(c.normal,sign*lambda[i]);
              normalImpulse=plus(normalImpulse,impulse);
              normalAngularImpulse=plus(normalAngularImpulse,cross(sub(c.point,share.center),impulse));
            }
            shares.set(share,{...response,volume:share.volume,mass:share.mass,center:[...share.center],velocity:response.velocityAt(share.center),
              normalImpulse,normalAngularImpulse,pairImpulse,pairAngularImpulse,
              pairImpulseErrorBound:errorsByShare.get(share)?.[0] ?? 0,pairAngularImpulseErrorBound:errorsByShare.get(share)?.[1] ?? 0,
              fieldImpulse:sub(sub(momentum.slice(0,3),normalImpulse),pairImpulse),
              fieldAngularImpulse:sub(sub(scale(momentum.slice(3),share.length),normalAngularImpulse),pairAngularImpulse)});
          }
        }
        return {status:'projected',responses,shares,speedRmsBound,ownerSpeedRmsBounds,refinementBounds,fullBlocks,radialBlocks,angularSectors,
          curvePairBlocks,amplitudes,solvedCurveModes:solved.solvedCurveModes ?? 0,omittedCurveRmsBound:Math.hypot(...curveErrors.values())/Math.sqrt(mobileMass),
          sourceIntegrals:measurements.integrals,boundedSourceBlocks:measurements.boundedBlocks,normalVelocityResidual:solved.normalVelocityResidual,fiberIntegrals,partialBlocks:uncertain.length,splits,
          contacts:contacts.flatMap((c,i)=>lambda[i]>0 ? [{left:c.left,right:c.right,leftMaterial:c.leftMaterial,rightMaterial:c.rightMaterial,
            point:[...c.point],normal:[...c.normal],impulse:lambda[i]}] : [])};
      }
      if(!Number.isFinite(maxOwnerBound) || splits===maxSplits)
        return {status:'unresolved',reason:'interaction support exceeds the requested speed error',speedRmsBound,ownerSpeedRmsBounds,splits};
      const order=remainder.map((v,i)=>{
        const key=group.get(uncertain[i].A.id), mass=minimumMass.get(key);
        return {v:errors.get(key)>allowedError.get(key) ? v/mass : 0,i};
      }).filter(e=>e.v>0).sort((a,b)=>b.v-a.v);
      const count=Math.min(order.length,maxSplits-splits,Math.max(1,Math.ceil(order.length/4)));
      const selected=new Set(order.slice(0,count).map(e=>e.i)), old=uncertain;
      uncertain=[];
      let changed=false;
      for(const [i,block] of old.entries()) {
        if(selected.has(i)) {
          if(block.fiber) {
            const {region,lo,hi,low}=block.fiber;
            const width=sub(hi,lo), k=width.indexOf(Math.max(...width)), mid=lo[k]+width[k]/2;
            if(mid!==lo[k] && mid!==hi[k]) {
              const leftHi=[...hi],rightLo=[...lo];
              leftHi[k]=rightLo[k]=mid;
              includeFiber(region.block,region,lo,leftHi,low);
              includeFiber(region.block,region,rightLo,hi,low);
              splits++; changed=true; continue;
            }
            uncertain.push(block); continue;
          }
          const left=length(sub(block.a.max,block.a.min))>=length(sub(block.b.max,block.b.min));
          const key=left ? 'a' : 'b', halves=bisectBlock(block[key],left ? block.A : block.B);
          if(halves) {
            labelHalves(block[key],halves,left ? block.A : block.B);
            for(const half of halves) include(pairBlock(left ? half : block.a,left ? block.b : half,block.A,block.B,block.domain,block.weight,block.accessible));
            splits++; changed=true; continue;
          }
        }
        uncertain.push(block);
      }
      if(!changed) return {status:'unresolved',reason:'interaction support reached coordinate precision',speedRmsBound,splits};
    }
  }
  function publicProjection(result) {
    const {shares,amplitudes,...value}=result;
    value.supportPieces=parts.length;
    if(enrich) Object.assign(value,{capProfileIndicator,limitedProfiles});
    if(result.ownerSpeedRmsBounds) value.velocityErrorAt=point=>pointError(owners,point,result.ownerSpeedRmsBounds);
    value.sourcePieces=owners.reduce((s,o)=>s+o.portions.length,0);
    value.unresolvedPartitionPieces=parts.reduce((s,p)=>s+Number(Boolean(p.shape.unresolvedPartition)),0);
    for(const key of ['ownerSpeedRmsBounds','refinementBounds']) if(result[key])
      value[key]=new Map([...groups].filter(([,g])=>g[0].free).map(([id,g])=>[id,Math.max(...g.map(o=>
        result[key].get(o.id)*Math.sqrt(o.carrier.mass/o.mass)))]));
    if(shares) {
      const traces=new Map(shares);
      for(const [share,r] of shares) if(share.carrier.remainder) {
        const remainder=share.carrier.remainder;
        const amplitude=amplitudes?.get(share.carrier) ?? 1;
        traces.set(share,{...r,curveAmplitude:amplitude,affineVelocityAt:r.velocityAt,
          velocityAt:p=>plus(r.velocityAt(p),remainderVelocity(remainder,p),amplitude)});
      }
      value.sectionPairForce=hasCurves ? ()=>({status:'unresolved',reason:'section work contains a carried cubic'}) :
        (point,normal)=>sectionPairForce(point,normal,result.responses);
      value.responses=new Map([...groups].map(([id,g])=>[id,materialResponse(g,traces)]));
    }
    if(result.contacts) value.contacts=result.contacts.map(({left,right,leftMaterial,rightMaterial,...c})=>{
      const a=groups.get(leftMaterial),b=groups.get(rightMaterial);
      return {...c,left:leftMaterial,right:rightMaterial,
        ...(a.length>1 ? {leftRegion:a.indexOf(owners[left].shares.get(leftMaterial))} : {}),
        ...(b.length>1 ? {rightRegion:b.indexOf(owners[right].shares.get(rightMaterial))} : {})};
    });
    return value;
  }
  function step(seconds,options,initial) {
    if((initial?.inertial || initial?.equilibrium) && !options?.motions?.size && owners.every(o=>!o.remainder && o.incoming.every(x=>x===0) &&
      initial.responses.get(o.id).velocity.every(x=>x===0)))
      return {status:'carried',unchanged:true,water:structuredClone(water),solids:structuredClone(solids),projection:publicProjection(initial)};
    const contacts=[...touching];
    let result,carried;
    for(let i=0;i<8;i++) {
      result=i===0 && initial ? initial : project(seconds,options,contacts);
      if(result.status!=='projected') return publicProjection(result);
      let freelyFalling=accelerating;
      if(result.contacts.some(c=>accelerating.has(c.left)!==accelerating.has(c.right))) {
        const grounded=new Set(fixed),links=attached.map(row=>[...row]);
        for(const c of result.contacts) { links[c.left].push(c.right); links[c.right].push(c.left); }
        for(const id of grounded) for(const other of links[id]) grounded.add(other);
        freelyFalling=new Set([...accelerating].filter(id=>!grounded.has(id)));
      }
      carried=carryVolumes(owners,result,seconds,freelyFalling,options?.acceleration ?? zero(),topology.features);
      if(!carried.constraints?.length) break;
      for(const {left,right,point,normal,limit,leftMaterial,rightMaterial} of carried.constraints) {
        const next=volumeContact(left,right,point,normal,size,limit,leftMaterial,rightMaterial);
        const index=contacts.findIndex(c=>c.row.every((v,k)=>v===next.row[k]));
        if(index<0) contacts.push(next);
        else if(contacts[index].limit>limit) contacts[index]=next;
      }
    }
    const projection=publicProjection(result);
    if(carried.status!=='carried') return {status:carried.status,reason:carried.reason,suggestedSeconds:carried.suggestedSeconds,projection};
    const record=({id,...rest})=>({...rest,id:owners[id].material});
    const curves=new Map();
    if(limitedProfiles && coefficient) {
      const minDensity=Math.min(...owners.filter(o=>o.free).map(o=>o.density));
      const attenuation=1/(1+2*seconds*density/(relaxationTime*minDensity));
      for(const o of owners) if(o.profileNormal && !o.remainder && o.shares.size===1) {
        const force=p=>sectionPairWork(parts,reachable,p,o.profileNormal,radius,coefficient,result.responses,o);
        const curve=recoverSectionShear(o,contacts,force,carried.maps.get(o),seconds*attenuation,profile.tolerance);
        if(curve) curves.set(o,curve);
      }
    }
    projection.carriedShearRegions=curves.size;
    const transported=[];
    for(const [id,g] of groups) if(g[0].water) {
      const regions=g.map(o=>{
        const {parts,velocity,velocityOrigin,gradient}=carried.water[o.id];
        const region={parts:o.indices.map(i=>parts[i]),velocity,velocityOrigin,gradient};
        if(o.carrier.remainder) return carryRemainder(o.carrier,carried.maps.get(o.carrier),region,result.amplitudes?.get(o.carrier));
        if(curves.has(o.carrier)) region.shear=curves.get(o.carrier);
        return region;
      });
      transported.push({id,density:g[0].density,...(regions.length===1 ? regions[0] : {regions})});
    }
    return {status:'carried',water:transported,solids:carried.solids.map(record),projection};
  }
  function velocityAt(point) {
    if(point.length!==3 || !point.every(Number.isFinite)) throw RangeError('Expected a finite three-dimensional query.');
    const owner=owners.find(o=>o.water && o.shapes.some(shape=>contains(shape,point)));
    return owner ? owner.modes.reduce((s,m,i)=>plus(s,modeAt(owner,m,point),owner.incoming[i]),zero()) : null;
  }
  const volumes=new Map([...groups].map(([id,g])=>[id,g.reduce((v,o)=>v+o.volume,0)]));
  return {owners,project,publicProjection,canRefine,step,velocityAt,volumes,sectionPairForce};
}

export function compileVolumeLaw(input) {
  const geometry=structuredClone(input);
  normalizeVolumeGeometry(geometry);
  if(!geometry.water?.length) throw RangeError('Supply occupied water to the volume law.');
  return hasShear(geometry) ? compileShearState(geometry,compileAffineLaw) : compileAffineLaw(geometry);
}

function compileAffineLaw(geometry) {
  const retained=compileSpace(geometry,false);
  let enriched,enrichedKey,boundary;
  function select(seconds,options) {
    const motions=options?.motions;
    const changed=Boolean(motions?.size);
    const base=changed ? compileSpace(geometry,false,motions) : retained;
    const result=base.project(seconds,options);
    const tolerance=options?.speedTolerance ?? .01,probes=options?.velocityProbes ?? [];
    const refine=base.canRefine && (result.status!=='projected' || Math.max(...result.refinementBounds.values())>tolerance);
    const inspect=base.canRefine && !refine && probes.some(p=>
      waterTraces(base.owners,p.point).some(o=>result.refinementBounds.get(o.id)>0));
    if(refine || inspect) {
      let space;
      try {
        const key=JSON.stringify([seconds,tolerance,probes.map(p=>[p.point,p.tolerance])]);
        if(!changed && key===enrichedKey) space=enriched;
        else {
          space=compileSpace(geometry,true,motions,{seconds,tolerance,probes,rate:1/geometry.relaxationTime});
          if(!changed) { enriched=space; enrichedKey=key; }
        }
      }
      catch(error) {
        if(!(error instanceof RangeError)) throw error;
        return {space:retained,result:{status:'unresolved',reason:error.message}};
      }
      if(!refine && !space.owners.some(o=>o.remainder)) {
        const comparisons=probes.map(p=>({point:[...p.point],tolerance:p.tolerance,
          bound:finerProbeBound(base.owners,space.owners,p.point,result.refinementBounds)}));
        if(comparisons.every(c=>c.bound<=c.tolerance))
          return {space:base,result:{...result,probeRefinementBounds:comparisons}};
      }
      return {space,result:space.project(seconds,options)};
    }
    return {space:base,result};
  }
  return {volumes:retained.volumes,velocityAt:retained.velocityAt,sectionPairForce:(point,normal)=>retained.sectionPairForce(point,normal),
    get boundary() {
      return boundary ??= volumeBoundary(retained.owners.filter(o=>o.water).map(owner=>({owner})));
    },
    project(seconds,options) {
      const {space,result}=select(seconds,options);
      return space.publicProjection(result);
    },
    step(seconds,options) {
      const {space,result}=select(seconds,options);
      return space.step(seconds,options,result);
    }};
}

// The clock retains each geometry and its own incoming affine field. Every
// successful interval feeds the same coupled law on the next invocation.
export function createVolumeMaterial(input) {
  const {time:restored=0,initialVolumes,...setup}=structuredClone(input);
  normalizeVolumeGeometry(setup);
  if(!(Number.isFinite(restored) && restored>=0)) throw RangeError('Invalid volume material time.');
  let state=setup, compiled=compileVolumeLaw(state), time=restored;
  const amounts=initialVolumes ? new Map(initialVolumes) : compiled.volumes;
  if(amounts.size!==compiled.volumes.size || [...compiled.volumes].some(([id,v])=>
    !(amounts.get(id)>0) || Math.abs(amounts.get(id)-v)>4096*Number.EPSILON*v)) throw RangeError('Snapshot material volume mismatch.');
  function advance(seconds,options={}) {
    const start=time,target=start+seconds,events=[];
    const {stepBudget=64,...parameters}=options;
    if(!(Number.isFinite(seconds) && seconds>=0 && Number.isFinite(target)) || (seconds>0 && target===time) ||
      !Number.isSafeInteger(stepBudget) || stepBudget<1) throw RangeError('Invalid volume material interval or step budget.');
    const pending=(reason,details={})=>({status:'unresolved',reason,elapsed:time-start,remaining:target-time,events,...details});
    const prescribed=new Set((state.solids ?? []).filter(o=>!o.free).map(o=>o.id));
    let motions=parameters.motions;
    let trials=0,nextTrial=Infinity;
    while(time<target) {
      const remaining=target-time;
      let h=Math.min(remaining,nextTrial);
      for(;;) {
        if(++trials>stepBudget) return pending('volume material step budget exhausted');
        if(time+h===time) return pending('volume material interval reached clock precision');
        let event;
        try {
          event=compiled.step(h,{acceleration:state.gravity ?? [0,-9.81,0],...parameters,motions});
          // An event search has already solved and proved this entire
          // shorter trajectory. Commit it through the same volume and
          // clock checks used for a successful full-duration proposal.
          if(event.prefix && event.prefix.seconds<h && time+event.prefix.seconds>time) {
            h=event.prefix.seconds; event=event.prefix.event;
          }
          if(event.status==='carried') {
            const next=event.unchanged ? state : {...state,water:event.water,solids:event.solids};
            const geometry=event.unchanged ? compiled : compileVolumeLaw(next);
            for(const [id,amount] of amounts) if(Math.abs(geometry.volumes.get(id)-amount)>4096*Number.EPSILON*amount)
              return pending('deformation changed the retained material volume');
            const begin=time;
            time=h===remaining ? target : time+h;
            events.push({begin,end:time,projection:event.projection});
            state=next; compiled=geometry;
            // Keep the integration scale across an intervening contact
            // event. Its arrival time can be far shorter than the next
            // interval the occupied integral can resolve.
            if(h===nextTrial) {
              const error=event.projection.speedRmsBound,tolerance=parameters.speedTolerance ?? .01;
              nextTrial=h*(error>0 ? Math.max(1,Math.min(2,.8*tolerance/error)) : 2);
            }
            // An initial velocity override on a free owner is consumed at
            // the first commit. Prescribed motions persist across substeps.
            if(motions) motions=new Map([...motions].filter(([id])=>prescribed.has(id)));
            break;
          }
        } catch(e) {
          if(!(e instanceof RangeError)) throw e;
          return pending(e.message);
        }
        if(!event.projection) return pending(event.reason,{speedRmsBound:event.speedRmsBound,ownerSpeedRmsBounds:event.ownerSpeedRmsBounds});
        const shorter=event.suggestedSeconds ?? h/2;
        if(!(shorter>0 && shorter<h) || (h<=remaining*2**-20 && !event.suggestedSeconds)) return pending(event.reason);
        if(event.accuracyLimited) nextTrial=shorter;
        h=shorter;
      }
    }
    return {status:'advanced',elapsed:time-start,remaining:0,events};
  }
  return {
    advance,
    velocityAt:point=>compiled.velocityAt(point),
    occupiedIntervals:(origin,destination)=>compiled.boundary.occupiedIntervals(origin,destination),
    get bounds(){return compiled.boundary.bounds;},
    snapshot:()=>({time,initialVolumes:[...amounts],...structuredClone(state)}),
    get time(){return time;},
  };
}
