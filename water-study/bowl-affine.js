// The depth is the push-forward of a parabolic cap by x = q + A X.
// Each time chart is the Taylor expansion of the continuum pressure equation.
import {H,R,rim,curvature,mass,bowlMass,bowlYawInertia,inertia,omega} from './bowl-law.js';
const frequency=omega*Math.sqrt(1+mass/bowlMass),reduced=mass*bowlMass/(mass+bowlMass);
const det=a=>a[0]*a[3]-a[1]*a[2];
const norm2=a=>a.reduce((v,x)=>v+x*x,0);
function singularValues(a){
 const biggest=(Math.hypot(a[0]+a[3],a[2]-a[1])+Math.hypot(a[0]-a[3],a[2]+a[1]))/2;
 return [biggest,det(a)/biggest];
}
function oscillator(s,dt){
 const c=Math.cos(frequency*dt),v=Math.sin(frequency*dt);
 return {heading:(s.heading+s.spin*dt)%(2*Math.PI),spin:s.spin,x:c*s.x+v*s.vx/frequency,z:c*s.z+v*s.vz/frequency,
   vx:c*s.vx-v*frequency*s.x,vz:c*s.vz-v*frequency*s.z};
}
export function basinEnergy(s){
 return bowlYawInertia*s.spin*s.spin/2+reduced*(s.vx*s.vx+s.vz*s.vz)/2+mass*omega**2*(s.x*s.x+s.z*s.z)/2+
    inertia*(norm2(s.V)+omega**2*(norm2(s.A)+2/det(s.A)))/4;
}
function outerBound(s){
 const K=(norm2(s.V)/omega**2+norm2(s.A))/2+1/det(s.A);
 let lo=1,hi=Math.sqrt(2*K);
 for(let i=0;i<37;i++){
   const l=(lo+hi)/2;
   if(l*l/2+1.5*l**(-2/3)>K)hi=l;else lo=l;
 }
 return R*hi+Math.hypot(s.x,s.z,s.vx/frequency,s.vz/frequency);
}
const order=28;
function timeChart(s){
 const sigma=singularValues(s.A)[1],v=Math.sqrt(norm2(s.V)),k=omega**2;
 // On this complex time disk, ||A-A0|| <= sigma/2. The pressure is analytic,
 // bounded by M, and the twice-integrated Picard map has Lipschitz factor <= 1/2.
 const M=k*(Math.sqrt(norm2(s.A))+sigma/2+8*Math.SQRT2/sigma**3);
 const L=k*(1+48/sigma**4);
 const radius=Math.min(sigma/(Math.hypot(v,Math.sqrt(sigma*M))+v),1/Math.sqrt(L));
 const a=[s.A,s.V.map(v=>v*radius)], determinant=[],squared=[],inverse=[];
 for(let n=0;n<=order-2;n++){
  let d=0;
  for(let i=0;i<=n;i++)d+=a[i][0]*a[n-i][3]-a[i][1]*a[n-i][2];
  determinant.push(d);
  let ds=0;for(let i=0;i<=n;i++)ds+=determinant[i]*determinant[n-i];squared.push(ds);
  let q=n===0?1:0;for(let i=1;i<=n;i++)q-=squared[i]*inverse[n-i];inverse.push(q/squared[0]);
  const rhs=a[n].map(v=>-v);
  for(let i=0;i<=n;i++){
   const f=inverse[n-i],m=a[i];rhs[0]+=f*m[3];rhs[1]-=f*m[2];rhs[2]-=f*m[1];rhs[3]+=f*m[0];
  }
  a.push(rhs.map(v=>v*k*radius*radius/((n+1)*(n+2))));
 }
 return {s,a,radius,end:s.time+radius/5};
}
function evaluate(chart,t){
 const u=(t-chart.s.time)/chart.radius,A=chart.a[order].slice(),V=[0,0,0,0];
 for(let i=order-1;i>=0;i--)for(let k=0;k<4;k++){
  V[k]=V[k]*u+A[k];A[k]=A[k]*u+chart.a[i][k];
 }
 return {time:t,...oscillator(chart.s,t-chart.s.time),A,V:V.map(v=>v/chart.radius)};
}
export function materialPoint(s,x,z){
 const dx=x-s.x,dz=z-s.z,a=s.A,d=det(a);
 return [(a[3]*dx-a[1]*dz)/d,(-a[2]*dx+a[0]*dz)/d];
}
export function waterAt(s,x,z){
 const [X,Z]=materialPoint(s,x,z),d=det(s.A),h=Math.max(0,H/d*(1-(X*X+Z*Z)/(R*R)));
 return {h,surface:curvature*(x*x+z*z)+h,u:s.vx+s.V[0]*X+s.V[1]*Z,v:s.vz+s.V[2]*X+s.V[3]*Z};
}
export class AffineBowl{
 constructor(){
  this.origin={time:0,x:0,z:0,vx:0,vz:0,heading:0,spin:0,A:[1,0,0,1],V:[0,0,0,0]};
  this.chart=null;this.still=true;
 }
 state(t){
  if(this.still)return {...this.origin,time:t,...oscillator(this.origin,t-this.origin.time)};
  if(!this.chart||t<this.chart.s.time)this.chart=timeChart(this.origin);
  while(t>this.chart.end)this.chart=timeChart(evaluate(this.chart,this.chart.end));
  return evaluate(this.chart,t);
 }
 apply(s,vx,vz,change){
  const candidate=f=>({...s,vx:s.vx+f*vx,vz:s.vz+f*vz,V:s.V.map((v,i)=>v+f*change[i])});
  let f=1;
  if(outerBound(candidate(1))>rim-.006){
   let lo=0,hi=1;for(let i=0;i<32;i++){const n=(lo+hi)/2;if(outerBound(candidate(n))<=rim-.006)lo=n;else hi=n;}f=lo;
  }
  this.origin=candidate(f);this.chart=null;
  // The handle reacts against the freely translating and rotating bowl.
  const a=s.A, angular=reduced*(s.x*vz-s.z*vx)+inertia/2*(
    a[0]*change[2]+a[1]*change[3]-a[2]*change[0]-a[3]*change[1]);
  this.origin.spin-=f*angular/bowlYawInertia;
  this.still=this.origin.V.every(v=>v===0) && s.A[0]===1 && s.A[3]===1 && s.A[1]===0 && s.A[2]===0;
  return f;
 }
 drive(time,vx=0,vz=0,spread=0,spin=0,strain=0){
  const s=this.state(time),a=s.A,d=det(a),w=spin/d,b=spread/Math.sqrt(d);
  return this.apply(s,vx,vz,[(b+strain)*a[0]-w*a[2],(b+strain)*a[1]-w*a[3],
    (b-strain)*a[2]+w*a[0],(b-strain)*a[3]+w*a[1]]);
 }
 swipe(time,x,z,jx,jz){
  const s=this.state(time),[X,Z]=materialPoint(s,x,z);
  if(Math.hypot(X,Z)>R*(1+1e-12))return 0;
  // Projection of a point impulse by virtual work against every affine test field.
  const f=2/inertia;return this.apply(s,jx/reduced,jz/reduced,[f*jx*X,f*jx*Z,f*jz*X,f*jz*Z]);
 }
}
export {det,singularValues};
