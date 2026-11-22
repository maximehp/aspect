import assert from 'node:assert/strict';
import {Flume,passages,depth,speed,gravity,density,corkArea,corkDraft,flightTime,FreeFlight,supplyFlight,spillFlight,pourVolume,pourDuration,spillTime,pistonLimit} from '../water-study/flume-law.js';

const close=(v,w,tol=1e-10)=>assert.ok(Math.abs(v-w)<tol,`expected ${w}, obtained ${v}`);
function integral(m,e,field){
  const r=m.reaches[e],p=m.profile(e);
  let sum=0;
  for(let i=1;i<p.length;i++){
    const mid=(p[i]+p[i-1])/2,half=(p[i]-p[i-1])/2,dist=half*Math.sqrt(3/5);
    sum+=half*(5*field(m.sample(e,mid-dist))+8*field(m.sample(e,mid))+5*field(m.sample(e,mid+dist)))/9;
  }
  return r.width*sum;
}
const take=new Flume(),push=.15,radius=.033;
take.brush(3,.23,push);take.advance(.025);
close(integral(take,3,f=>density*depth*f.velocity),density*depth*passages[3].width*push*radius*8/9);
const expectedEnergy=density*passages[3].width*depth*push**2*radius*44/135;
close(integral(take,3,f=>density/2*(gravity*(f.height-depth)**2+depth*f.velocity**2)),expectedEnergy);
close(take.volume(),take.restVolume);
const open=new Flume(),closed=new Flume();
closed.setGate(0);
for(const m of [open,closed]){m.brush(1,.18,.14);m.advance(.106/speed);}
assert.ok(open.sample(2,.046).velocity>.06);
close(closed.sample(2,.046).velocity,0);
closed.advance(.021/speed);close(closed.sample(1,.24).velocity,0);
const pour=new Flume();pour.pour();pour.advance(flightTime/2);close(pour.volume(),pour.restVolume);
assert.ok(pour.nozzle.at(pour.time).sum>0);
pour.advance(pourDuration+flightTime);close(pour.inlet.at(pour.time).sum,pourVolume);
// The geometric intersection and the momentum of a continuous jet have a
// separate check using the emitted flux and ordinary volume quadrature.
const inclined=new FreeFlight([.12,.20,-.03],[.41,-.17,.51],[-.11,-.03,.12],[.16,1,-.22]);
const grazing=new FreeFlight([0,0,0],[0,gravity,0],[0,gravity/2,0],[0,1,0]);
close(grazing.duration,1);
const impact=inclined.at(inclined.duration);
close(.16*(impact.x+.11)+impact.y+.03-.22*(impact.z-.12),0);
const flowing=new Flume();flowing.pour();
let jetResidual=0;
for(const flight of [supplyFlight,spillFlight,inclined]){
  const t=.62,signal=flowing.nozzle,D=flight.duration;
  const inventory=flight.inventory(signal,t), eps=2e-6;
  const before=flight.inventory(signal,t-eps),after=flight.inventory(signal,t+eps);
  const v=flight.at(D),last=[v.vx,v.vy,v.vz],p=[0,0,0];let total=0;
  const breaks=[0,...signal.parts.map(f=>t-f.t).filter(x=>x>0&&x<D),D].sort((a,b)=>a-b);
  for(let i=1;i<breaks.length;i++){
    const mid=(breaks[i]+breaks[i-1])/2,half=(breaks[i]-breaks[i-1])/2;
    for(const n of [-1,1]){
      const age=mid+n*half/Math.sqrt(3),v=flight.at(age),dm=signal.at(t-age).v*half;
      total+=dm;[v.vx,v.vy,v.vz].forEach((speed,j)=>p[j]+=density*dm*speed);
    }
  }
  close(total,inventory.volume);
  for(let j=0;j<3;j++){
    close(p[j],inventory.momentum[j]);
    const flux=density*(flight.velocity[j]*signal.at(t).v-last[j]*signal.at(t-D).v);
    const net=flux-(j===1?gravity*density*total:0);
    jetResidual=Math.max(jetResidual,Math.abs(net-(after.momentum[j]-before.momentum[j])/(2*eps)));
  }
}
assert.ok(jetResidual<1e-8);
const floating=new Flume();floating.dip();floating.advance(.25);
close(floating.floatState().draft,corkDraft+.023);
close(floating.floatState().force,density*gravity*corkArea*(corkDraft+.023));
close(floating.volume(),floating.restVolume);
floating.advance(.5);close(floating.floatState().draft,corkDraft);
const spilling=new Flume();spilling.setTilt(-2);spilling.advance(4);
assert.ok(spilling.caught()>.0003);
close(integral(spilling,5,f=>f.height-depth),spilling.caught());
close(spilling.volume()+spilling.inFlight(),spilling.restVolume);
console.log('Tilt alone delivered',Math.round(spilling.caught()*1e6),'mL after four seconds.');

const authored=passages.flatMap((r,e)=>{
  const n=97;
  return Array.from({length:n},(_,i)=>({...r,x:r.x+i*r.length/n,length:r.length/n,
    left:i===0?r.left:`seam-${e}-${i}`,right:i===n-1?r.right:`seam-${e}-${i+1}`}));
}).reverse();
const a=new Flume(),b=new Flume(authored);
assert.equal(b.reaches.length,a.reaches.length);assert.equal(b.waves.length,a.waves.length);
const mapping=a.reaches.map(r=>b.reaches.findIndex(s=>s.left===r.left&&s.right===r.right));
let fullBalance=0,balance=0,shape=0,disagreement=0,travelError=0,physicalMin=Infinity,physicalMax=-Infinity;
for(let k=0;k<430;k++){
  for(const m of [a,b]){
    if(k%76===0)m.pour();if(k%91===0)m.shove();
    if(k%29===2)m.brush(m===a?k%6:mapping[k%6],.15,.14*Math.cos(k));
    if(k%57===22)m.dip();if(k%44===15)m.setTilt(2*Math.cos(k*.11));
    if(k%33===1)m.setGate(.5+.5*Math.cos(k*.5));
  }
  const dt=.14+Math.sin(k)*.032;a.advance(dt);
  for(let n=0;n<7;n++)b.advance(dt/7);
  const t=a.time, stock=4*pourVolume-a.nozzle.at(t).sum;
  fullBalance=Math.max(fullBalance,Math.abs(stock+supplyFlight.inventory(a.nozzle,t).volume+
    a.volume()+a.inFlight()-(4*pourVolume+a.restVolume)));
  balance=Math.max(balance,Math.abs(a.volume()+a.inFlight()-a.restVolume-a.inlet.at(t).sum));
  for(let e=0;e<passages.length;e++){
    const f=a.sample(e,.1),g=b.sample(mapping[e],.1);
    disagreement=Math.max(disagreement,Math.abs(f.height-g.height));
    physicalMin=Math.min(f.height,physicalMin);physicalMax=Math.max(f.height,physicalMax);
  }
  if(k%23===1){
    const volume=a.reaches.reduce((sum,r,e)=>sum+integral(a,e,f=>f.height),0)
      +passages[4].width*depth*a.piston.at(t).sum-corkArea*a.floatState().draft;
    shape=Math.max(shape,Math.abs(volume-a.volume()),Math.abs(integral(a,5,f=>f.height-depth)-a.caught()));
  }
  travelError=Math.max(travelError,Math.abs(a.piston.at(t).sum)-pistonLimit);
}
console.log({authored:authored.length,physicalReaches:b.reaches.length,volumeResidual:balance,fullBalance,jetResidual,
  directGeometryResidual:shape,maxHeightDifference:disagreement,travelError,physicalMin,physicalMax});
assert.ok(fullBalance<1e-10&&balance<1e-10&&shape<1e-10&&disagreement<1e-9&&travelError<1e-10&&physicalMin>0);
