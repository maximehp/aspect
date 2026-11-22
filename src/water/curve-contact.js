// Zero-area contact has a normal constraint and no water-solid pair
// volume. Couple both bodies in the ordinary pressure minimization. The
// water's self-pair block includes its current curved occupied geometry.
import { cross, dot, length, plus, scale, sub } from './geometry.js';
import { affineResponse, modeAt, motionCoordinates } from './volume-domain.js';
import { inner, projectVolume } from './volume-projection.js';
import { convexSupport } from './volume-support.js';
import { carryVolumes } from './volume-carry.js';
import { chartSurface, sweptChartSurface } from './curve-surface.js';
import { chartFace, sweptChartFace } from './curve-face.js';

const zero=()=>[0,0,0];

export function chartContact(record,frame,motion,body) {
  const shape=body.shapes.length===1 ? body.shapes[0] : convexSupport(body.shapes);
  if(!shape) return null;
  const domains=[[chartFace(record,frame,shape),sweptChartFace],[chartSurface(record,frame,shape),sweptChartSurface]]
    .filter(([geometry])=>geometry);
  if(!domains.length) return null;
  const geometry=domains.find(([g])=>!g.sites.length)?.[0] ?? domains[0][0];
  const {owner}=record,size=3+motion.mass.length;
  const solid={...body,offset:size},indices=Array.from({length:size},(_,i)=>i);
  const water={...owner,offset:0,modes:indices,inertia:indices.map(i=>indices.map(j=>
    owner.mass*(i<3 || j<3 ? Number(i===j) : motion.mass[i-3][j-3])))};
  const rowAt=(point,normal)=>[...motion.basisAt(point).map(v=>-dot(normal,v)),
    ...solid.modes.map(m=>dot(normal,modeAt(solid,m,point)))];
  return (method,duration,options,project)=>{
    if(options.motions && [...options.motions.keys()].some(id=>id!==solid.id)) return null;
    const g=options.acceleration ?? zero(),override=options.motions?.get(solid.id);
    const dry=override ? motionCoordinates(solid,override) : [...solid.incoming];
    function trial(h,locating=false) {
    const constraint=(site,limit)=>({...site,row:rowAt(site.point,site.normal),limit,initialLimit:limit});
    const constraints=geometry.sites.map(site=>constraint(site,0));
    const variables=size+dry.length;
    const external=(pair,amount,translation,seconds)=>{
      const incoming=[...zero(),...motion.preferred,...dry],start=3+motion.firstStrain;
      for(let i=0;i<3;i++) incoming[size+i]+= (solid.free ? seconds*g[i] : 0)-translation[i];
      const metric=Array.from({length:variables},()=>new Float64Array(variables));
      pair.forEach((row,i)=>metric[start+i].set(row,start));
      const {result,lambda,normalVelocityResidual}=projectVolume([water,solid],constraints,metric,incoming,amount);
      const q=Array.from(result),rigidMotion=q.slice(size);
      for(let i=0;i<3;i++) rigidMotion[i]+=translation[i];
      const rigid=affineResponse(solid,rigidMotion);
      Object.assign(rigid,{normalImpulse:zero(),normalAngularImpulse:zero(),pairImpulse:zero(),pairAngularImpulse:zero()});
      const contacts=[],impulse=zero(),torque=zero();
      constraints.forEach(({point,normal:n},i)=>{
        if(lambda[i]<=0) return;
        const v=scale(n,lambda[i]),arm=cross(sub(point,motion.center),v);
        for(let j=0;j<3;j++) { impulse[j]+=v[j]; torque[j]+=arm[j]; }
        rigid.normalImpulse=plus(rigid.normalImpulse,v,-1);
        rigid.normalAngularImpulse=plus(rigid.normalAngularImpulse,cross(sub(point,rigid.center),v),-1);
        contacts.push({left:solid.id,right:water.id,point,normal:n,impulse:lambda[i],initialGap:constraints[i].gap ?? 0});
      });
      const jump=q.map((x,i)=>x-incoming[i]);
      let inertialLoss=0;
      for(const o of [water,solid]) if(o.free) {
        const dq=jump.slice(o.offset,o.offset+o.modes.length);
        inertialLoss+=o.inertia.reduce((v,row,i)=>v+.5*dq[i]*inner(row,dq),0);
      }
      const strain=q.slice(start,size);
      const pairLoss=amount*pair.reduce((v,row,i)=>v+strain[i]*inner(row,strain),0);
      const normalWork=-constraints.reduce((v,c,i)=>v+lambda[i]*inner(c.row,q),0);
      return {q:q.slice(3,size),translation:q.slice(0,3),rigid,contacts,normalVelocityResidual,
        impulse,torque,energy:{inertialLoss,pairLoss,normalWork}};
    };
    // A translation tangent to every active normal has zero pair work
    // and leaves the pressure rows unchanged. Its component of gravity
    // is therefore freely accelerated even at a prescribed support.
    function driftGravity(projection) {
      if(solid.free || !projection.contacts.length || !g.some(x=>x)) return g;
      const basis=[];
      let tangent=g;
      for(const {normal} of projection.contacts) {
        let v=normal;
        for(const n of basis) v=plus(v,n,-dot(v,n));
        const size=length(v);
        if(size<=128*Number.EPSILON) continue;
        if(basis.length===2) return zero();
        const n=scale(v,1/size);
        basis.push(n); tangent=plus(tangent,n,-dot(tangent,n));
      }
      return tangent;
    }
    function carry(projection,seconds) {
      const waterGravity=driftGravity(projection);
      try {
        const carried=carryVolumes([solid],projection,seconds,solid.free ? new Set([solid.id]) : null,g);
        const next=motion.carry(projection.responses.get(water.id),seconds,waterGravity,projection);
        return {status:'carried',water:[next],solids:carried.solids,projection};
      } catch(e) {
        if(!(e instanceof RangeError)) throw e;
        return {status:'unresolved',reason:e.message,projection,accuracyLimited:true,suggestedSeconds:seconds/2};
      }
    }
    let initial;
    for(let iteration=0;iteration<9;iteration++) {
      let projection;
      try { projection=project(h,options,external,solid); }
      catch(e) {
        if(!(e instanceof RangeError) || method==='project' || !initial) throw e;
        return {status:'unresolved',reason:e.message,projection:initial,accuracyLimited:true,suggestedSeconds:h/2};
      }
      if(method==='project') return projection;
      if(projection.status!=='projected') {
        const ratio=(options.speedTolerance ?? .01)/projection.speedRmsBound;
        return ratio>0 ? {...projection,projection,accuracyLimited:true,suggestedSeconds:h*Math.max(.0625,Math.min(.5,.8*ratio))} : projection;
      }
      const fluid=projection.responses.get(water.id),rigid=projection.responses.get(solid.id);
      initial ??= projection;
      function swept(p,seconds,inspect=false) {
        const f=p.responses.get(water.id),r=p.responses.get(solid.id);
        const dg=solid.free ? zero() : driftGravity(p);
        let best={safe:false,deficit:Infinity},release=0;
        for(const [domain,check] of domains) {
          const bound=check(domain,f,r,seconds,motion.mean,dg,inspect,seconds*(options.speedTolerance ?? .01));
          if(bound.safe) return bound;
          release=Math.max(release,bound.release ?? 0);
          const useful=Boolean(bound.witnesses?.length),prior=Boolean(best.witnesses?.length);
          if((useful && !prior) || (useful===prior && bound.deficit<best.deficit)) best=bound;
        }
        return {...best,release};
      }
      const sweep=swept(projection,h,geometry.sites.length>0);
      if(sweep.safe) {
        if(iteration) {
          // Tightening bounds can overshoot once the geometry responds.
          // Relax them back toward the instantaneous constrained minimum.
          // Every accepted trial still proves its complete swept gap.
          const f=initial.responses.get(water.id),r=initial.responses.get(solid.id);
          const limits=constraints.map(({point,normal,limit,initialLimit})=>({limit,
            start:initialLimit ?? Math.max(limit,dot(normal,sub(r.velocityAt(point),f.velocityAt(point))))}));
          let lo=0,hi=1;
          const change=Math.max(...limits.map(c=>c.start-c.limit));
          for(let k=0;k<40 && (hi-lo)*change>(options.speedTolerance ?? .01)/4;k++) {
            const mid=(lo+hi)/2;
            constraints.forEach((c,i)=>{ const {start,limit}=limits[i]; c.limit=start+(limit-start)*mid; });
            try {
              const trial=project(h,options,external,solid);
              if(trial.status==='projected' && swept(trial,h).safe) {projection=trial; hi=mid; continue;}
            } catch(e) { if(!(e instanceof RangeError)) throw e; }
            lo=mid;
          }
          projection.sweptLimitFraction=hi;
        }
        return carry(projection,h);
      }
      // A wholly clear intermediate pose separates two pressure events.
      // Recalculate the first admissible interval before applying any
      // impulse associated with a later approach.
      if(!geometry.sites.length || (!iteration && sweep.release) || !sweep.witnesses?.length || !Number.isFinite(sweep.deficit)) {
        if(locating) return {status:'unresolved',reason:'the shortened pressure trajectory lacks a swept proof',projection};
        // Duration changes the pair minimizer itself. Locate the event
        // on freshly solved durations to avoid a succession of committed
        // steps that only approach the contact asymptotically.
        let lo=0,hi=1,proven;
        if(sweep.release) {
          const fraction=sweep.release;
          try {
            const p=project(h*fraction,options,external,solid);
            if(p.status==='projected' && swept(p,h*fraction).safe) {lo=fraction; proven=p;}
            else hi=fraction;
          } catch(e) { if(!(e instanceof RangeError)) throw e; hi=fraction; }
        }
        for(let i=0;i<60;i++) {
          const mid=(lo+hi)/2;
          if(mid===lo || mid===hi) break;
          try {
            const p=project(h*mid,options,external,solid);
            if(p.status==='projected' && swept(p,h*mid).safe) {lo=mid; proven=p; continue;}
          } catch(e) { if(!(e instanceof RangeError)) throw e; }
          hi=mid;
        }
        const seconds=h*lo;
        const prefix=!iteration && proven && seconds<h ? carry(proven,seconds) : null;
        return {status:'unresolved',reason:'the curved boundary approaches a supporting plane during the drift',
          projection,suggestedSeconds:seconds || h/2,prefix:prefix?.status==='carried' ? {seconds,event:prefix} : undefined};
      }
      // An instantaneous constraint belongs to the material in contact.
      // Satisfy the swept inequalities there first. A separate extremum
      // reaching the solid is an event even if another site stays loaded.
      const local=sweep.witnesses.filter(w=>w.gap<=geometry.eps+h*(options.speedTolerance ?? .01));
      if(!local.length) return {status:'unresolved',reason:'a new material site approaches during sustained contact',projection,laterContact:true};
      // Only consider separated extrema when the swept certificate has
      // actually failed at them. Allow each to close its current gap over
      // this drift before asking for a stricter inequality.
      const added=geometry.nearby?.filter(site=>
        !constraints.some(c=>length(sub(c.point,site.point))<=geometry.eps) &&
        local.some(w=>length(sub(w.point,site.point))<=geometry.eps));
      if(added?.length) {
        for(const site of added) constraints.push(constraint(site,Math.max(0,site.gap)/h));
        continue;
      }
      // A new extremum can reach the finite face during an interval
      // that started in contact. Its gap derivative uses both fields at
      // one world point. The current gap enters the Bernstein deficit,
      // so a separated witness can retain a positive closing speed.
      for(const {point,normal,gap,correction} of local) {
        const limit=dot(normal,sub(rigid.velocityAt(point),fluid.velocityAt(point)))-correction;
        const prior=constraints.find(c=>length(sub(c.point,point))<=geometry.eps &&
          length(sub(c.normal,normal))<=256*Number.EPSILON);
        if(prior) prior.limit=Math.min(prior.limit,limit);
        else constraints.push({point,normal,gap,limit,row:rowAt(point,normal)});
      }
    }
    return {status:'unresolved',reason:'curved pressure and swept admissibility need a shorter interval',
      projection:initial,accuracyLimited:true,suggestedSeconds:h/2};
    }
    const result=trial(duration);
    if(!result.laterContact) return result;
    let lo=0,hi=duration,prefix;
    for(let k=0;k<60;k++) {
      const mid=(lo+hi)/2;
      if(mid===lo || mid===hi) break;
      try {
        const next=trial(mid,true);
        if(next.status==='carried') {lo=mid; prefix=next; continue;}
      } catch(e) {if(!(e instanceof RangeError)) throw e;}
      hi=mid;
    }
    return {...result,suggestedSeconds:lo || duration/2,prefix:prefix && {seconds:lo,event:prefix}};
  };
}
