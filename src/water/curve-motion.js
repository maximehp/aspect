// Inertia on the occupied image of a material chart. A two-point rule in
// each lateral coordinate and a four-point rule in depth integrate every
// product of affine and cubic velocities exactly (degrees two and six).
import { contains, cross, dot, plus, scale, sub } from './geometry.js';
import { gauss } from './ball-sections.js';
import { axes } from './volume-moments.js';
import { factorSystem } from './section-linear.js';
import { cubicAt } from './curve-fibers.js';
import { exponential } from './volume-carry.js';

const zero=()=>[0,0,0];
const apply=(g,r)=>g.map(row=>dot(row,r));
const sum=(sites,fn)=>sites.reduce((a,node)=>plus(a,fn(node),node.w),zero());
const gram=(sites,basis)=>basis.map((_,i)=>basis.map((__,j)=>sites.reduce((v,k)=>v+k.w*dot(k.rows[i],k.rows[j]),0)));
const combine=(vectors,weights)=>vectors.reduce((a,v,i)=>plus(a,v,weights[i]),zero());

export function chartMotion(record,frame) {
  const {s,owner}=record,sites=[];
  const {U,V,W,bottom,t0,dt}=frame;
  for(const [u,wu] of gauss(4)) {
    const t=t0+dt*u,c=cubicAt(s.velocity,t),d=cubicAt(s.displacement,t);
    for(const [a,wa] of gauss(2)) for(const [b,wb] of gauss(2)) {
      const r=plus(plus(plus(d,W,u),U,a-.5),V,b-.5);
      sites.push({r,c,t,w:wu*wa*wb});
    }
  }
  const offset=sum(sites,k=>k.r),center=plus(bottom,offset),mean=sum(sites,k=>k.c);
  const modes=owner.modes.slice(3),unit=owner.length;
  const matrices=modes.map(m=>axes.map((_,i)=>axes.map((__,j)=>m[j+1][i]/unit)));
  const rowsAt=r=>matrices.map(g=>apply(g,r));
  for(const k of sites) {
    k.r=sub(k.r,offset); k.c=sub(k.c,mean); k.rows=[...rowsAt(k.r),k.c];
  }
  const indices=sites[0].rows.map((_,i)=>i),mass=gram(sites,indices),inverse=factorSystem(mass);
  const matrix=q=>axes.map((_,i)=>axes.map((__,j)=>matrices.reduce((v,g,k)=>v+q[k]*g[i][j],0)));
  const nonlinear=indices.length-1,firstStrain=3;
  function extension([x,y,z],jump,row) {
    row[0]=(x*x-y*y)/unit; row[1]=(y*y-z*z)/unit;
    row[2]=2*x*y/unit; row[3]=2*x*z/unit; row[4]=2*y*z/unit;
    row[5]=jump[0]*x+jump[1]*y+jump[2]*z;
  }
  const incomingAmplitude=record.incomingAmplitude ?? 1;
  const preferred=[...owner.incoming.slice(3),incomingAmplitude];
  function solve(pair,amount) {
    const system=mass.map((row,i)=>row.map((v,j)=>v+(i>=firstStrain && j>=firstStrain ? amount*pair[i-firstStrain][j-firstStrain] : 0)));
    const delta=factorSystem(system)(indices.map(i=>i<firstStrain ? 0 :
      -amount*pair[i-firstStrain].reduce((v,a,j)=>v+a*preferred[j+firstStrain],0)));
    return preferred.map((v,i)=>v+delta[i]);
  }
  function basisAt(p) {
    const t=dot(s.coordinate,sub(p,s.origin));
    return [...axes,...rowsAt(sub(p,center)),sub(cubicAt(s.velocity,t),mean)];
  }
  function amplification(p) {
    if(!Array.isArray(p) || p.length!==3 || !p.every(Number.isFinite)) throw RangeError('Expected a finite velocity probe.');
    const t=dot(s.coordinate,sub(p,s.origin)),d=cubicAt(s.displacement,t);
    if(!owner.shapes.some(shape=>contains(shape,sub(p,d)))) return null;
    const rows=[...rowsAt(sub(p,center)),sub(cubicAt(s.velocity,t),mean)];
    // Cauchy-Schwarz for the map from mass norm to each component.
    return Math.sqrt(1+axes.reduce((v,_,j)=>{
      const rhs=rows.map(r=>r[j]),col=inverse(rhs);
      return v+rhs.reduce((a,x,k)=>a+x*col[k],0);
    },0));
  }
  function response(q,h,g,shift=zero()) {
    const gradient=matrix(q),amplitude=q[nonlinear],velocity=plus(plus(plus(record.base(center),mean,incomingAmplitude),g,h),shift);
    if(!velocity.every(Number.isFinite)) throw RangeError('Curved material acceleration exceeds the finite velocity range.');
    const affineVelocityAt=p=>plus(plus(velocity,mean,-amplitude),apply(gradient,sub(p,center)));
    return {center,velocity,gradient,curveAmplitude:amplitude,volume:owner.volume,mass:owner.mass,
      angularVelocity:scale(q.slice(0,3),1/unit),
      pairImpulse:zero(),normalImpulse:zero(),pairAngularImpulse:zero(),normalAngularImpulse:zero(),
      affineVelocityAt,velocityAt:p=>plus(affineVelocityAt(p),cubicAt(s.velocity,dot(s.coordinate,sub(p,s.origin))),amplitude)};
  }
  function carry(result,h,g,projection) {
    const {gradient,curveAmplitude:a,velocity}=result;
    const f=exponential(gradient.map(row=>scale(row,h))),shift=plus(scale(velocity,h),g,-.5*h*h);
    const newCenter=plus(center,shift),map=p=>plus(newCenter,apply(f,sub(p,center)));
    const b=s.velocity.map(c=>scale(sub(c,mean),a));
    const displacement=s.displacement.map((d,i)=>apply(f,plus(d,b[i],h)));
    const coordinate=Array.from(factorSystem(axes.map((_,j)=>f.map(row=>row[j])))(s.coordinate));
    const next=sites.map(k=>{
      const c=scale(k.c,a),r=apply(f,plus(k.r,c,h)),v=plus(apply(gradient,k.r),c);
      const direction=apply(f,k.c);
      return {w:k.w,r,v,direction,target:plus(v,direction,-a),rows:rowsAt(r)};
    });
    // Transfer material-label velocity in the new mass metric. Preserve
    // angular momentum about the moving center as well as the mean.
    const affine=factorSystem(gram(next,modes));
    const fitField=field=>affine(modes.map((_,i)=>next.reduce((v,k)=>v+k.w*dot(k.rows[i],k[field]),0)));
    const fixed=fitField('target'),curveFit=fitField('direction');
    let work=0,curveMass=0;
    for(const k of next) {
      const remainder=sub(k.direction,combine(k.rows,curveFit));
      work+=k.w*dot(remainder,sub(k.target,combine(k.rows,fixed)));
      curveMass+=k.w*dot(remainder,remainder);
    }
    // The part orthogonal to all affine modes also has zero torque.
    // Its exact scalar mass fit can preserve more label velocity without
    // altering the prescribed mean or angular momentum.
    const change=curveMass>0 ? work/curveMass : 0,carriedAmplitude=a+change;
    const fit=Array.from(fixed,(x,i)=>x-change*curveFit[i]);
    for(const k of next) k.target=plus(k.v,k.direction,-carriedAmplitude);
    const controls=s.velocity.map(c=>scale(apply(f,sub(c,mean)),carriedAmplitude));
    const torque=sum(next,k=>cross(k.r,sub(combine(k.rows,fit),k.target)));
    const old=sum(sites,k=>cross(k.r,plus(apply(gradient,k.r),k.c,a)));
    const carried=sum(next,k=>cross(k.r,k.v));
    const inertia=axes.map((axis,i)=>axis.map((v,j)=>next.reduce((a,k)=>a+k.w*(v*dot(k.r,k.r)-k.r[i]*k.r[j]),0)));
    const spin=factorSystem(inertia)(sub(sub(old,carried),torque));
    const newGradient=matrix(fit).map((row,i)=>row.map((v,j)=>v+cross(spin,axes[j])[i]));
    if(projection) {
      let energy=0,squared=0;
      for(const k of next) {
        const delta=sub(apply(newGradient,k.r),k.target);
        energy+=k.w*dot(delta,plus(k.v,delta,.5));
        squared+=k.w*dot(delta,delta);
      }
      projection.carriedCurveAmplitude=carriedAmplitude;
      projection.waterTransportEnergyChange=owner.mass*energy;
      projection.waterTransportSpeedRms=Math.sqrt(squared);
      projection.recoveredTransportMeanSquare=change*change*curveMass;
    }
    return {id:owner.id,density:owner.density,velocityOrigin:newCenter,velocity,
      parts:owner.shapes.map(shape=>({faces:shape.mesh.faces,vertices:shape.vertices.map(map)})),
      gradient:newGradient,shear:{origin:map(s.origin),coordinate,velocity:controls,displacement}};
  }
  return {mass,inverse,extension,solve,amplification,response,carry,preferred,firstStrain,basisAt,mean,center};
}
