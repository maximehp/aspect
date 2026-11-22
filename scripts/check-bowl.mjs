import assert from 'node:assert/strict';
import {H,R,rho,g,volume,mass,bowlMass,bowlYawInertia,curvature,stage,inertia,omega,rim} from '../water-study/bowl-law.js';
import {AffineBowl as Bowl,waterAt as field,basinEnergy as energy,det,singularValues} from '../water-study/bowl-affine.js';
const frequency=omega*Math.sqrt(1+mass/bowlMass),TAU=Math.PI*2;
function propagate(s,t){
  const dt=t-s.time, a=frequency*dt, c=Math.cos(a), d=Math.sin(a);
  const phase=omega*dt, turns=Math.floor((phase+Math.PI)/TAU), p=phase-turns*TAU;
  const co=Math.cos(p),si=Math.sin(p),k=Math.hypot(omega,s.j);
  // The norm of this complex harmonic oscillator solves the nonlinear scale equation.
  const re=s.b*co+s.db*si/omega, im=k*si/(s.b*omega), b=Math.hypot(re,im);
  const dre=-omega*s.b*si+s.db*co, dim=k*co/s.b;
  return {time:t, x:s.x*c+s.vx*d/frequency, z:s.z*c+s.vz*d/frequency,
    vx:s.vx*c-frequency*s.x*d,vz:s.vz*c-frequency*s.z*d,
    b,db:(re*dre+im*dim)/b,j:s.j,
    angle:(s.angle+s.j/k*(Math.atan2(im,re)+turns*TAU))%TAU};
}
const close=(a,b,tol=2e-9)=>assert.ok(Math.abs(a-b)<tol,'expected '+b+', got '+a);
const times=[.011,.15,.52,.93,3.4,7.3,71.1];
const a=new Bowl();a.drive(0,.26,-.13,.78,1.22,.89);
let worstPDE=0,worstWork=0,worstStage=0,worstVolume=0,worstAngular=0;
function integrate(s){
 const move=stage(s), totals={V:0,E:bowlMass*(move.vx**2+move.vz**2)/2+bowlYawInertia*s.spin**2/2,px:bowlMass*move.vx,pz:bowlMass*move.vz,fx:0,fz:0,L:bowlMass*(move.x*move.vz-move.z*move.vx)+bowlYawInertia*s.spin};
 const nodes=[-.8611363115940526,-.3399810435848563,.3399810435848563,.8611363115940526];
 const weights=[.3478548451374539,.6521451548625461,.6521451548625461,.3478548451374539];
 for(let i=0;i<4;i++)for(let j=0;j<12;j++){
  const r=R*(nodes[i]+1)/2,angle=j*Math.PI/6,dA=det(s.A)*r*weights[i]*R*Math.PI/12;
  const X=r*Math.cos(angle),Z=r*Math.sin(angle);
  const x=s.x+s.A[0]*X+s.A[1]*Z,z=s.z+s.A[2]*X+s.A[3]*Z,f=field(s,x,z),dm=rho*f.h*dA;
  const vx=move.vx+f.u,vz=move.vz+f.v;
  totals.V+=f.h*dA;totals.px+=dm*vx;totals.pz+=dm*vz;
  totals.E+=dm*((vx*vx+vz*vz)/2+g*(curvature*(x*x+z*z)+f.h/2));
  totals.fx+=dm*g*2*curvature*x;totals.fz+=dm*g*2*curvature*z;
  totals.L+=dm*((x+move.x)*vz-(z+move.z)*vx);
 }
 return totals;
}
const round=new Bowl();const filled=round.drive(0,.17,.13,.71,1.23);close(filled,1);
let roundError=0;
for(const time of times){
 const ref=propagate({time:0,x:0,z:0,vx:.17,vz:.13,b:1,db:.71,j:1.23,angle:0},time),s=round.state(time);
 const c=Math.cos(ref.angle),v=Math.sin(ref.angle),rot=[c,-v,v,c],spin=[-v,-c,c,-v];
 for(let j=0;j<4;j++)roundError=Math.max(roundError,Math.abs(s.A[j]-ref.b*rot[j]),Math.abs(s.V[j]-ref.db*rot[j]-ref.j/ref.b*spin[j]));
}
assert.ok(roundError<5e-11);
const circulation=s=>s.A[1]*s.V[0]+s.A[3]*s.V[2]-s.A[0]*s.V[1]-s.A[2]*s.V[3];
const initial=a.state(0),E0=integrate(initial).E,L0=integrate(initial).L;
const relabeled=new Bowl(),co=Math.cos(.71),si=Math.sin(.71);
const rotate=m=>[m[0]*co+m[1]*si,-m[0]*si+m[1]*co,m[2]*co+m[3]*si,-m[2]*si+m[3]*co];
relabeled.origin={...initial,A:rotate(initial.A),V:rotate(initial.V)};relabeled.still=false;
for(const time of times){
 const s=a.state(time),body=stage(s),m=integrate(s),eps=1e-5;
 close(circulation(s),circulation(initial),2e-12);
 const u=field(s,.024,.018),v=field(relabeled.state(time),.024,.018);
 for(const key of ['h','u','v'])close(u[key],v[key],5e-12);
 const before=a.state(time-eps),after=a.state(time+eps),vel0=stage(before),vel1=stage(after);
 const ax=(vel1.vx-vel0.vx)/(2*eps),az=(vel1.vz-vel0.vz)/(2*eps);
 worstStage=Math.max(worstStage,Math.abs(m.fx-bowlMass*ax),Math.abs(m.fz-bowlMass*az));
 worstVolume=Math.max(worstVolume,Math.abs(m.V-volume));worstWork=Math.max(worstWork,Math.abs(m.E-E0),Math.abs(m.E-energy(s)));
 worstAngular=Math.max(worstAngular,Math.abs(m.L-L0));
 close(m.px,0);close(m.pz,0);close(m.fx,body.fx);close(m.fz,body.fz);
 for(const [dx,dz] of [[.041,-.018],[.099,.020],[-.033,-.054]]){
  const x=s.x+dx,z=s.z+dz,f=field(s,x,z);
  const grad=(lo,hi,func)=>(func(hi)-func(lo))/(2*eps);
  const X=fn=>grad(field(s,x-eps,z),field(s,x+eps,z),fn),Z=fn=>grad(field(s,x,z-eps),field(s,x,z+eps),fn);
  const T=fn=>grad(field(before,x,z),field(after,x,z),fn);
  const massEq=T(f=>f.h)+X(f=>f.h*f.u)+Z(f=>f.h*f.v);
  const xEq=T(f=>f.u)+f.u*X(f=>f.u)+f.v*Z(f=>f.u)+g*X(f=>f.surface)+ax;
  const zEq=T(f=>f.v)+f.u*X(f=>f.v)+f.v*Z(f=>f.v)+g*Z(f=>f.surface)+az;
  worstPDE=Math.max(worstPDE,Math.abs(massEq),Math.abs(xEq),Math.abs(zEq));
 }
}
const cut=new Bowl();cut.drive(0,.26,-.13,.78,1.22,.89);
for(let i=1;i<=347;i++)cut.drive(i/11);
for(const key of ['x','z','vx','vz'])close(cut.state(71.1)[key],a.state(71.1)[key],3e-12);
for(const key of ['A','V'])for(let j=0;j<4;j++)close(cut.state(71.1)[key][j],a.state(71.1)[key][j],8e-12);
const shove=new Bowl(),x=.13,z=.025,jx=.24,jz=.34;
const fraction=shove.swipe(0,x,z,jx,jz);close(fraction,1);
const s=shove.state(0),stage0=stage(s);close(bowlMass*stage0.vx,-jx);close(bowlMass*stage0.vz,-jz);
close(mass*(s.vx+stage0.vx),jx);close(integrate(s).L,0);close(-bowlYawInertia*s.spin,x*jz-z*jx);
const shore=new Bowl();shore.drive(0,.50);
const peak=Math.PI/(2*omega*Math.sqrt(1+mass/bowlMass)),probe=R+.025;
close(field(shore.state(0),probe,0).h,0);assert.ok(field(shore.state(peak),probe,0).h>.006);close(field(shore.state(3*peak),probe,0).h,0);
const stress=new Bowl();
for(let i=0;i<200;i++){const t=i*.19;stress.drive(t,Math.cos(i)*.55,Math.sin(.2*i)*.3,Math.sin(.7*i)*2.2,Math.sin(i)*2.7);
 const state=stress.state(t+.12);assert.ok(Math.hypot(state.x,state.z)+R*singularValues(state.A)[0]<rim);assert.ok(H/det(state.A)>0);}
assert.ok(worstVolume<1e-14 && worstWork<1e-11 && worstAngular<1e-12 && worstPDE<2e-7 && worstStage<1e-7);
console.log({roundError,worstPDE,worstWork,worstStage,worstVolume,worstAngular,shorelineRiseMm:field(shore.state(peak),probe,0).h*1000});
