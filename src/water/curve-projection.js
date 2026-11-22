// Frozen occupied-chart projection of the shared mass and pair objective.
import { chartContact } from './curve-contact.js';
import { pairStrength } from './exchange-law.js';
import { chartPrism } from './curve-fibers.js';
import { boundedChartMetric } from './curve-quadrature.js';
import { chartMotion } from './curve-motion.js';
import { inner } from './volume-projection.js';

const sectionPairForce=()=>({status:'unresolved',reason:'section work on a curved occupied chart has no reduction'});

export function chartProjection(record,setup) {
  const frame=chartPrism(record);
  if(!frame) return null;
  const motion=chartMotion(record,frame),{owner}=record;
  let integrate;
  const levels=new Map();
  const empty={middle:Array.from({length:6},()=>new Float64Array(6)),panels:0,
    work:{diskIntegrals:0,diskNodes:0,startStrips:0,depthNodes:0}};
  const strength=pairStrength(setup.density ?? 1000,setup.radius,setup.relaxationTime);
  const modes=motion.preferred.length,k=motion.firstStrain;
  // E bounds the signed metric error in quadratic form. In the inverse
  // mass norm, the residual is at most sqrt(lambdaMax(M^-1 E) * qᵀEq).
  // The six nonzero eigenvalues are real and nonnegative. Repeatedly
  // squaring a normalized matrix bounds its spectral radius from above.
  const errorNorms=new WeakMap();
  function speedBound(error,q,amount) {
    let normBound=errorNorms.get(error);
    if(normBound===undefined) {
      let t=error.map(values=>{
        const row=Array.from({length:modes},(_,j)=>j<k ? 0 : values[j-k]);
        return Array.from(motion.inverse(row)).slice(k);
      });
      const norm=rows=>Math.max(...rows.map(row=>row.reduce((v,x)=>v+Math.abs(x),0)));
      const size=norm(t);
      if(!size) return 0;
      t=t.map(row=>row.map(v=>v/size));
      for(let step=0;step<3;step++)
        t=t.map(row=>row.map((_,j)=>row.reduce((v,x,l)=>v+x*t[l][j],0)));
      normBound=size*(norm(t)+128*Number.EPSILON)**(1/8);
      errorNorms.set(error,normBound);
    }
    const energy=error.reduce((sum,row,i)=>sum+q[k+i]*row.reduce((v,x,j)=>v+x*q[k+j],0),0);
    if(!(energy>=0)) throw RangeError('Curved pair enclosure reached arithmetic precision.');
    return amount*Math.sqrt(normBound*energy);
  }
  function project(h,options,external,solid) {
    const g=options.acceleration ?? [0,0,0],budget=options.maxSplits ?? 128;
    if(!Array.isArray(g) || g.length!==3 || !g.every(Number.isFinite) || !Number.isSafeInteger(budget) || budget<0)
      throw RangeError('Invalid acceleration or pair integration budget.');
    let limit=options.speedTolerance ?? .01;
    for(const {point,tolerance} of options.velocityProbes ?? []) {
      const gain=motion.amplification(point);
      if(gain!==null) limit=Math.min(limit,tolerance/gain);
    }
    const amount=h*strength/owner.mass;
    if(!Number.isFinite(amount)) throw RangeError('Interaction impulse is outside the available range.');
    if(solid?.free) limit=Math.min(limit,(options.speedTolerance ?? .01)*Math.sqrt(solid.mass/owner.mass));
    const mean=external && motion.response(motion.preferred,h,g).velocity;
    // All relative extensions vanish for a common rigid velocity.
    // If the pressure-only minimum also lies in that null space it is
    // already the minimum with pair work, for any positive strength.
    const zeroStrain=q=>q.slice(k).every(v=>v===0);
    const rigidTrial=amount && zeroStrain(motion.preferred) && external ? external(empty.middle,0,mean,h) : null;
    const idle=zeroStrain(rigidTrial?.q ?? motion.preferred);
    const integratePair=amount && !idle;
    let panels=1;
    for(;;) {
      if(integratePair && !levels.has(panels)) {
        integrate ??= boundedChartMetric(frame,record.s,setup.radius,motion.extension);
        levels.set(panels,integrate(panels));
      }
      const latest=integratePair ? levels.get(panels) : empty;
      const contact=(idle && rigidTrial) || external?.(latest.middle,amount*owner.mass,mean,h);
      const q=contact?.q ?? motion.solve(latest.middle,amount),speedRmsBound=integratePair ? speedBound(latest.error,q,amount) : 0;
      const ownerSpeedRmsBounds=new Map([[owner.id,speedRmsBound]]);
      if(solid?.free) ownerSpeedRmsBounds.set(solid.id,speedRmsBound*Math.sqrt(owner.mass/solid.mass));
      if(speedRmsBound<=limit) {
        const response=motion.response(q,h,g,contact?.translation);
        const projection={status:'projected',responses:new Map([[owner.id,response]]),supportPieces:1,
          sourcePieces:owner.shapes.length,solvedCurveModes:1,curveDepthPanels:latest.panels,curveIntegrationWork:latest.work,
          incomingCurveSpeedBound:0,incomingCurvePositionBound:0,speedRmsBound,ownerSpeedRmsBounds,
          contacts:[],normalVelocityResidual:0,sectionPairForce,velocityErrorAt:p=>{
            const gain=motion.amplification(p); return gain===null ? null : gain*speedRmsBound;
          }};
        if(contact) {
          response.normalImpulse=contact.impulse; response.normalAngularImpulse=contact.torque;
          projection.responses.set(solid.id,contact.rigid); projection.contacts=contact.contacts;
          projection.normalVelocityResidual=contact.normalVelocityResidual;
          projection.supportPieces++; projection.sourcePieces+=solid.shapes.length;
          projection.curvedContactSolve=true; projection.materialEnergy=contact.energy;
        } else {
          const delta=q.map((x,i)=>x-motion.preferred[i]),strain=q.slice(k);
          const inertialLoss=.5*owner.mass*motion.mass.reduce((v,row,i)=>v+delta[i]*inner(row,delta),0);
          const pairLoss=amount*owner.mass*latest.middle.reduce((v,row,i)=>v+strain[i]*inner(row,strain),0);
          projection.materialEnergy={inertialLoss,pairLoss,normalWork:0};
        }
        return projection;
      }
      if(latest.panels>=budget+1) return {status:'unresolved',
        reason:'curved occupied chord integration exceeds the requested speed error',speedRmsBound,ownerSpeedRmsBounds};
      panels=Math.min(2*latest.panels,budget+1);
    }
  }
  const evaluate=(method,h,options)=>{
    const p=project(h,options);
    if(method==='project' || p.status!=='projected') return p;
    try {
      const water=motion.carry(p.responses.get(owner.id),h,options.acceleration ?? [0,0,0],p);
      return {status:'carried',water:[water],solids:[],projection:p};
    } catch(e) {
      if(!(e instanceof RangeError)) throw e;
      return {status:'unresolved',reason:e.message,projection:p,accuracyLimited:true,suggestedSeconds:h/2};
    }
  };
  let pair;
  evaluate.withSolid=(method,h,options,solid)=>{
    if(pair===undefined) pair=chartContact(record,frame,motion,solid);
    return pair && pair(method,h,options,project);
  };
  return evaluate;
}
