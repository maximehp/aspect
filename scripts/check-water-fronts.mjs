import assert from 'node:assert/strict';
import {planarFront} from '../water-study/open-front.js';
const g=9.81,c=h=>Math.sqrt(g*h);
const cases=[
 [{h:.08,u:0},{h:0,u:0}], [{h:0,u:0},{h:.08,u:0}], [{h:0,u:9},{h:0,u:-3}],
 [{h:.06,u:-2,v:.1},{h:.06,u:2,v:-.22}], [{h:.06,u:2,v:.24},{h:.06,u:-2,v:-.16}], [{h:.06,u:1,v:.24},{h:.06,u:-1,v:-.16}],
 [{h:.1,u:0},{h:.015,u:0}], [{h:.015,u:0},{h:.1,u:0}], [{h:.10,u:.14,v:.6},{h:.10,u:.14,v:-.3}]
];
let worst=0,dissipation=0;
for(const [L,R] of cases){
 const front=planarFront(L,R),a=-7,b=7,t=1.1;
 const m=front.inventory(a,b,t),old=front.inventory(a,b,0);
 const flux=s=>[s.h*s.u,s.h*s.u**2+g*s.h**2/2,s.h*s.u*(s.v??0)];
 const f=flux(L),q=flux(R);
 for(const [i,key] of ['volume','momentum','transverse'].entries())worst=Math.max(worst,Math.abs(m[key]-old[key]-t*(f[i]-q[i])));
 const mid=front.inventory(a,.134,t),end=front.inventory(.134,b,t);
 for(const key of Object.keys(m))worst=Math.max(worst,Math.abs(m[key]-mid[key]-end[key]));
 const cuts=[a,...front.knots.map(v=>t*v),b];
 const energy=s=>s.h*(s.u*s.u+(s.v??0)**2+g*s.h)/2;
 let E=0;for(let i=1;i<cuts.length;i++){
  const half=(cuts[i]-cuts[i-1])/2,mean=half+cuts[i-1],d=half*Math.sqrt(3/5)/t;
  E+=half*(5*energy(front.sample(mean/t-d))+8*energy(front.sample(mean/t))+5*energy(front.sample(mean/t+d)))/9;
 }
 const ef=s=>(energy(s)+g*s.h*s.h/2)*s.u;
 const loss=-a*energy(L)+b*energy(R)+t*(ef(L)-ef(R))-E;
 assert.ok(loss> -1e-12);dissipation=Math.max(dissipation,loss);
}
const depth=.06,d=c(depth),gap=planarFront({h:depth,u:-2},{h:depth,u:2});
assert.equal(gap.sample(0).h,0);assert.ok(gap.sample(1.05*(2-2*d)).h>0);
const coll=planarFront({h:depth,u:2,v:.24},{h:depth,u:-2,v:-.16});
assert.ok(coll.middleDepth>2*depth);assert.equal(coll.sample(-.001).v,.24);assert.equal(coll.sample(.001).v,-.16);
const perturb=1e-6,normal=planarFront({h:depth+perturb,u:0},{h:depth-perturb,u:0});
assert.ok(Math.abs(normal.sample(0).u/perturb-d/depth)<1e-8);
assert.ok(worst<1e-12 && dissipation>.01);
console.log({worstBudgetResidual:worst,oneSecondDryWidth:2*(2-2*d),collisionDepth:coll.middleDepth,maxShockEnergyLoss:dissipation});

// Incoming fans that meet across a dry strip. This is an early-time asymptotic
// budget, not an exact finite-time animation or a solver for a train of shocks.
const U=2*c(.06),halfGap=.36,touch=halfGap/U;
const A=Math.SQRT2*U*U/(3*g*touch),B=U/(9*Math.SQRT2*touch);
const rightFan=planarFront({h:0,u:0},{h:.06,u:0});
const meeting=[];
for(const ratio of [.04,.02,.01,.005,.0025,.00125]){
 const tau=ratio*touch,t=touch+tau,shock=B*tau*tau,shockSpeed=2*B*tau;
 const upstream=rightFan.sample((shock-halfGap)/t);
 const h=A*tau,u=-shock/tau;
 const incomingMass=rightFan.inventory(-2*halfGap,shock-halfGap,t).volume;
 const mass=h*shock;
 const massFlux=upstream.h*(shockSpeed-upstream.u);
 const massResidual=Math.abs(h*(shockSpeed-u)/massFlux-1);
 const incomingPressure=upstream.h*(upstream.u-shockSpeed)**2+g*upstream.h**2/2;
 const pressureResidual=Math.abs((h*(u-shockSpeed)**2+g*h*h/2)/incomingPressure-1);
 const storageResidual=Math.abs(mass/incomingMass-1);
 meeting.push({ratio,massResidual,pressureResidual,storageResidual});
}
for(let i=1;i<meeting.length;i++)for(const key of ['massResidual','pressureResidual','storageResidual']){
 assert.ok(meeting[i][key]/meeting[i-1][key]<.53);
}
console.log('Opposing dry tips, relative leading-order residuals:',meeting[0],meeting.at(-1));
const F=A*(3*B/U-5/(3*touch))-8*B*B/g;
const C=B*(3*B/U-2/touch)-F*B/A+B**3/(3*g*A);
const corrected=[];
for(const {ratio} of meeting){
 const tau=ratio*touch,t=touch+tau,shock=tau*tau*(B+C*tau),y=shock/(tau*tau),speed=tau*(2*B+3*C*tau);
 const h=A*tau+tau*tau*(F-y*y/g);
 const u=-y*tau-tau*tau*(F*y+5*y**3/(3*g))/A;
 const up=rightFan.sample((shock-halfGap)/t),input=rightFan.inventory(-2*halfGap,shock-halfGap,t).volume;
 const m=tau**3*(A*y+tau*(F*y-y**3/(3*g)));
 corrected.push({ratio,storage:Math.abs(m/input-1),flux:Math.abs(h*(speed-u)/(up.h*(speed-up.u))-1),
   pressure:Math.abs((g*h*h/2+h*(speed-u)**2)/(g*up.h**2/2+up.h*(speed-up.u)**2)-1)});
}
for(let i=1;i<corrected.length;i++)for(const key of ['storage','flux','pressure']){
 assert.ok(corrected[i][key]/corrected[i-1][key]<.28);
}
console.log('Next order:',corrected[0],corrected.at(-1));
