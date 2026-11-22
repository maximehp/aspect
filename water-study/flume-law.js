// Linear free-surface gravity waves in a branching flume, all quantities SI.
// Boundary signals are quadratic between physical wavefronts. No spatial mesh or time step.
import {gravity,density,waveSpeed} from './hydrostatic.js';
export {gravity,density};
export const depth=.066,speed=waveSpeed(depth);
const length=.24, width=.34, strokeArea=width*depth;
export const travel=length/speed, pourVolume=.00045, pourDuration=1.35;
export const nozzleSpeed=1.20, fall=.046;
export const crest=depth+.004, spillDrop=.082;
export const spillPort={x:.24,z:.188, width:.048, velocity:.82, conductance:.097};
// A continuous emission-time coordinate. Both jets use this solution in air.
export class FreeFlight {
  constructor(origin,velocity,receiver,normal){
    this.origin=origin;this.velocity=velocity;
    const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
    const initialGap=dot(origin.map((x,i)=>x-receiver[i]),normal);
    const times=roots(initialGap,dot(velocity,normal),-gravity*normal[1]/2).filter(t=>t>0);
    this.duration=Math.min(Infinity,...times);
    if(!Number.isFinite(this.duration))throw RangeError('Jet misses the receiving plane.');
  }
  at(age){
    const [x,y,z]=this.origin,[vx,vy,vz]=this.velocity;
    return {x:x+vx*age,y:y+age*(vy-gravity*age/2),z:z+vz*age,vx,vy:vy-gravity*age,vz};
  }
  inventory(signal,t){
    const now=signal.at(t),then=signal.at(t-this.duration);
    const volume=now.sum-then.sum;
    if(volume===0)return {volume:0,momentum:[0,0,0]};
    const ageMoment=now.second-then.second-this.duration*then.sum;
    return {volume,momentum:this.velocity.map((v,i)=>density*(v*volume-(i===1?gravity*ageMoment:0)))};
  }
}
export const supplyFlight=new FreeFlight([-.459,.169,-.055],[0,-nozzleSpeed,0],[0,.169-fall,0],[0,1,0]);
export const spillFlight=new FreeFlight([spillPort.x,crest,spillPort.z],[0,0,spillPort.velocity],[0,crest-spillDrop,0],[0,1,0]);
export const flightTime=supplyFlight.duration,spillTime=spillFlight.duration;
export const pistonLimit=.028, damper=18;
export const cork=Object.freeze({radius:.036, height:.052, density:360});
export const corkArea=Math.PI*cork.radius**2, corkDraft=cork.height*cork.density/density;
export const passages=[
  {name:'Inlet',left:0,right:1,x:-2*length,length,z:0,width},
  {name:'Far arm',left:1,right:2,x:-length,length,z:-.1025,width:.135},
  {name:'Far arm',left:2,right:3,x:0,length,z:-.1025,width:.135},
  {name:'Near arm',left:1,right:3,x:-length,length:2*length,z:.1025,width:.135},
  {name:'Outlet',left:3,right:4,x:length,length,z:0,width},
  {name:'Catch tray',left:5,right:6,x:-2*length,length:3*length,z:.305,width:.156,floor:-.116}
];
// Drop transparent authored cuts before allocating histories or scheduling waves.
export function compilePassages(authored){
  const incidence=new Map(), functional=new Set([0,1,2,3,4,6]);
  for(const r of authored){
    if(!(r.width>0 && r.length>0 && [r.x,r.z,r.length,r.width,r.floor??0].every(Number.isFinite)))
      throw RangeError('Invalid flume geometry');
    for(const n of [r.left,r.right]){if(!incidence.has(n))incidence.set(n,[]);incidence.get(n).push(r);}
  }
  const next=new Map(),previous=new Set();
  for(const [n,a] of incidence){
    if(functional.has(n)||a.length!==2)continue;
    const incoming=a.find(r=>r.right===n),outgoing=a.find(r=>r.left===n);
    if(!incoming||!outgoing||incoming===outgoing||incoming.width!==outgoing.width||
       incoming.z!==outgoing.z||(incoming.floor??0)!==(outgoing.floor??0))continue;
    if(Math.abs(incoming.x+incoming.length-outgoing.x)>32*Number.EPSILON*Math.max(1,Math.abs(outgoing.x)))continue;
    next.set(incoming,outgoing);previous.add(outgoing);
  }
  return authored.filter(r=>!previous.has(r)).map(first=>{
    let last=first;while(next.has(last))last=next.get(last);
    return first===last?{...first}:{...first,right:last.right,length:last.x+last.length-first.x};
  });
}
const accelerationFactor=port=>(port%2?1:-1)*speed/2;
const slack=t=>32*Number.EPSILON*Math.max(1,Math.abs(t));

// A hand impulse sets a continuous initial velocity footprint with zero change in height.
const knots=[-1,-1/3,1/3,1];
function bump(x,w){
  const u=x/w,epsilon=slack(x)/w;
  if(u< -1-epsilon || u>=1-epsilon)return {v:0,d:0,k:0};
  if(u< -1/3-epsilon)return {v:1.5*(1+u)**2,d:3*(1+u)/w,k:3/(w*w)};
  if(u<1/3-epsilon)return {v:1-3*u*u,d:-6*u/w,k:-6/(w*w)};
  return {v:1.5*(1-u)**2,d:-3*(1-u)/w,k:3/(w*w)};
}
function bumpArea(x,w){
  const u=x/w;
  if(u<=-1)return 0;
  if(u>=1)return 8*w/9;
  return .5*w*((u+1)**3-3*Math.max(0,u+1/3)**3+3*Math.max(0,u-1/3)**3);
}
function roots(c,b,a){
  if(a===0)return b===0?[]:[-c/b];
  const disc=b*b-4*a*c;
  if(disc<0)return [];
  if(disc===0)return [-b/(2*a)];
  const q=-.5*(b+(b>=0?1:-1)*Math.sqrt(disc));
  return [q/a,c/q];
}
function pulse(signal,start,w,peak){
  return knots.map(u=>{
    const f=bump(u*w,w),t=start+(1+u)*w;
    signal.set(t,peak*f.v,peak*f.d,peak*f.k);
    return t;
  });
}

class Signal {
  constructor(){this.parts=[{t:0,v:0,d:0,k:0,sum:0,second:0}];}
  at(t){
    const parts=this.parts;
    if(t < parts[0].t-slack(t))return {v:0,d:0,k:0,sum:0,second:0};
    let lo=0,hi=parts.length;
    while(lo+1<hi){const k=(lo+hi)>>1;if(parts[k].t<=t+slack(t))lo=k;else hi=k;}
    const p=parts[lo],dt=t-p.t;
    return {v:p.v+dt*(p.d+p.k*dt/2),d:p.d+p.k*dt,k:p.k,sum:p.sum+dt*(p.v+dt*(p.d/2+p.k*dt/6)),
      second:p.second+dt*(p.sum+dt*(p.v/2+dt*(p.d/6+dt*p.k/24)))};
  }
  set(t,v,d,k=0){
    const old=this.at(t);
    if(Math.abs(old.v-v)<3e-14 && Math.abs(old.d-d)<3e-14 && Math.abs(old.k-k)<3e-13)return false;
    const p={t,v,d,k,sum:old.sum,second:old.second},a=this.parts;
    if(Math.abs(a[a.length-1].t-t)<=slack(t))a[a.length-1]=p;else a.push(p);
    return true;
  }
  trim(t){
    const a=this.parts;
    let i=0;while(i+1<a.length && a[i+1].t<t)i++;
    if(i)a.splice(0,i);
  }
}

// Coalesce events with the same physical arrival time, including along equal-length routes.
class Fronts {
  constructor(){this.list=[];}
  add(t,node){
    const a=this.list;
    let lo=0,hi=a.length;
    while(lo<hi){const k=(lo+hi)>>1;if(a[k].t<t-slack(t))lo=k+1;else hi=k;}
    if(a[lo] && Math.abs(a[lo].t-t)<=slack(t))a[lo].nodes.add(node);
    else a.splice(lo,0,{t,nodes:new Set([node])});
  }
}

export class Flume {
  constructor(authored=passages){
    this.reaches=compilePassages(authored);
    this.ports=new Map();
    this.reaches.forEach((r,e)=>{
      for(const [n,p] of [[r.left,2*e],[r.right,2*e+1]]){
        if(!this.ports.has(n))this.ports.set(n,[]);
        this.ports.get(n).push(p);
      }
    });
    this.time=0;this.gate=1;this.tilt=0;this.stock=4;this.inletEnds=0;this.strokeEnds=0;
    this.waves=Array.from({length:2*this.reaches.length},()=>new Signal());
    this.gravityIntegral=new Signal();this.nozzle=new Signal();this.inlet=new Signal();this.hand=new Signal();
    this.immersionRate=new Signal();this.dipEnds=0;
    this.spill=new Signal();this.sillAt=Infinity;
    this.piston=new Signal();this.pistonDrive=new Signal();this.fronts=new Fronts();
    this.kicks=[];
    this.lastTrim=0;this.restVolume=this.reaches.reduce((m,e)=>m+e.width*e.length*depth,0)-corkArea*corkDraft;
  }
  edge(port){return this.reaches[port>>1];}
  incoming(port,t){
    const p=this.waves[port^1].at(t-this.edge(port).length/speed);
    const tilt=this.gravityIntegral.at(t),factor=accelerationFactor(port);
    let v=p.v-factor*tilt.v,d=p.d-factor*tilt.d,curvature=p.k;
    const dir=port%2?1:-1;
    for(const k of this.kicks)if(k.e===(port>>1)){
      const delay=dir>0?(this.edge(port).length-k.s)/speed:k.s/speed;
      const f=bump(t-k.t-delay,k.w);v+=dir*k.a*f.v;d+=dir*k.a*f.d;curvature+=dir*k.a*f.k;
    }
    return {v,d,k:curvature};
  }
  scatter(node){
    const t=this.time, links=this.ports.get(node), incoming=links.map(p=>this.incoming(p,t));
    const tilt=this.gravityIntegral.at(t);
    // A restriction gives the two mouths a symmetric linear head loss.
    const coupling=node===2?this.gate:(node===1||node===3?.94:1);
    const admittance=links.reduce((s,p)=>s+this.edge(p).width*speed*coupling,0);
    let flow=node===0?this.inlet.at(t):node===1?this.immersionRate.at(t):node===6?this.spill.at(t-spillTime):{v:0,d:0,k:0};
    if(node===4){
      const i=incoming[0], force=this.hand.at(t), y=width*speed;
      const impedance=damper+density*gravity*strokeArea**2/y;
      const u=(force.v+2*density*gravity*strokeArea*i.v)/impedance;
      const du=(force.d+2*density*gravity*strokeArea*i.d)/impedance;
      const ku=(force.k+2*density*gravity*strokeArea*i.k)/impedance;
      const position=this.piston.at(t).sum;
      this.pistonDrive.set(t,u,du,ku);
      const outward=(v,d,k)=>v>1e-12 || (Math.abs(v)<=1e-12 && (d>1e-12 || (Math.abs(d)<=1e-12 && k>0)));
      const held=(position>=pistonLimit-1e-12 && outward(u,du,ku)) ||
                 (position<=-pistonLimit+1e-12 && outward(-u,-du,-ku));
      const velocity=held?0:u, slope=held?0:du;
      this.piston.set(t,velocity,slope,held?0:ku);
      flow={v:-strokeArea*velocity,d:-strokeArea*slope,k:held?0:-strokeArea*ku};
    }
    let h=flow.v,dh=flow.d,kh=flow.k;
    for(let j=0;j<links.length;j++){
      const c=coupling*this.edge(links[j]).width*speed;
      h+=2*c*incoming[j].v;dh+=2*c*incoming[j].d;kh+=2*c*incoming[j].k;
    }
    if(admittance){h/=admittance;dh/=admittance;kh/=admittance;}
    if(node===3){
      // An atmospheric standpipe with linear hydraulic resistance. Its head and
      // all travelling waves are quadratic up to the next arrival or lip crossing.
      const threshold=crest-depth, excess=h-threshold;
      const atLip=Math.abs(excess)<2e-13;
      const candidates=roots(atLip?0:excess,dh,kh/2).filter(v=>v>slack(t));
      this.sillAt=t+Math.min(Infinity,...candidates);
      let q=0,dq=0,kq=0;
      if((atLip && (dh>0 || (dh===0 && kh>0))) || (!atLip && excess>0)){
        const fraction=admittance/(admittance+spillPort.conductance);
        h=threshold+Math.max(0,excess)*fraction;dh*=fraction;kh*=fraction;
        q=spillPort.conductance*(h-threshold);dq=spillPort.conductance*dh;kq=spillPort.conductance*kh;
      }
      if(this.spill.set(t,q,dq,kq))this.fronts.add(t+spillTime,6);
    }
    for(let j=0;j<links.length;j++){
      const p=links[j],i=incoming[j],factor=accelerationFactor(p);
      const outgoing=i.v+coupling*(h-2*i.v)-factor*tilt.v;
      const slope=i.d+coupling*(dh-2*i.d)-factor*tilt.d;
      if(this.waves[p].set(t,outgoing,slope,i.k+coupling*(kh-2*i.k)))this.fronts.add(t+this.edge(p).length/speed,(p%2?this.edge(p).left:this.edge(p).right));
    }
  }
  // The piston position is cubic between physical arrivals. Its velocity roots
  // divide that cubic into monotone intervals for locating a travel stop.
  stopEvent(until){
    const t=this.time,dt=until-t,p=this.piston.at(t),drive=this.pistonDrive.at(t);
    if(p.v===0 && p.d===0 && p.k===0){
      if(Math.abs(p.sum)<pistonLimit-1e-12)return Infinity;
      const times=roots(drive.v,drive.d,drive.k/2).filter(v=>v>slack(t)&&v<=dt);
      return t+Math.min(Infinity,...times);
    }
    const ends=roots(p.v,p.d,p.k/2).filter(v=>v>0 && v<dt).sort((a,b)=>a-b);
    ends.push(dt);
    const position=s=>p.sum+s*(p.v+s*(p.d/2+s*p.k/6));
    let lo=0;
    for(const hi of ends){
      const last=position(hi),first=position(lo);
      const wall=last>pistonLimit && first<=pistonLimit ? pistonLimit :
                 last< -pistonLimit && first>=-pistonLimit ? -pistonLimit : null;
      if(wall!==null){
        let low=lo,high=hi;
        for(let i=0;i<52;i++){
          const mid=(low+high)/2;
          if((position(mid)-wall)*(last-wall)>0)high=mid;else low=mid;
        }
        if(high>slack(t))return t+high;
      }
      lo=hi;
    }
    return Infinity;
  }
  advance(dt){
    if(!Number.isFinite(dt)||dt<0)throw RangeError('Invalid elapsed time');
    const end=this.time+dt;
    while(this.time<end){
      const front=this.fronts.list[0], due=front && front.t<=end+slack(end);
      const until=Math.min(due?Math.min(front.t,end):end,this.sillAt);
      const stop=this.stopEvent(until);
      if(stop<until-slack(until)){
        this.time=stop;this.scatter(4);continue;
      }
      this.time=until;
      const nodes=due && front.t<=until+slack(until)?this.fronts.list.shift().nodes:new Set();
      if(stop<=until+slack(until))nodes.add(4);
      if(this.sillAt<=until+slack(until))nodes.add(3);
      for(const n of nodes)this.scatter(n);
    }
    if(end-this.lastTrim>2*travel){
      for(let p=0;p<this.waves.length;p++)this.waves[p].trim(end-this.edge(p).length/speed-slack(end));
      for(const s of [this.piston,this.pistonDrive,this.gravityIntegral,this.inlet,this.hand,this.immersionRate])s.trim(end);
      this.nozzle.trim(end-flightTime);
      this.spill.trim(end-spillTime-slack(end));
      this.kicks=this.kicks.filter(k=>end<k.t+this.reaches[k.e].length/speed+k.w);
      this.lastTrim=end;
    }
  }
  pour(){
    if(this.stock===0||this.time<this.inletEnds)return false;
    this.stock--;const t=this.time,half=pourDuration/2,peak=9*pourVolume/(8*half);
    pulse(this.nozzle,t,half,peak);
    for(const knot of pulse(this.inlet,t+flightTime,half,peak))this.fronts.add(knot,0);
    this.inletEnds=t+2*half;
    return true;
  }
  shove(strength=1){
    if(this.time<this.strokeEnds)return false;
    const t=this.time, half=.14, peak=-4.1*Math.max(-1,Math.min(1,strength));
    for(const knot of pulse(this.hand,t,half,peak))if(knot>t)this.fronts.add(knot,4);
    this.strokeEnds=t+2*half;this.scatter(4);
    return true;
  }
  dip(){
    if(this.time<this.dipEnds)return false;
    const t=this.time,half=.105,hold=.18,peak=9*corkArea*.023/(8*half);
    // The applied load increases smoothly, holds, then releases the displaced volume.
    for(const [start,amplitude] of [[t,peak],[t+2*half+hold,-peak]]){
      for(const knot of pulse(this.immersionRate,start,half,amplitude))if(knot>t)this.fronts.add(knot,1);
    }
    this.dipEnds=t+4*half+hold;this.scatter(1);return true;
  }
  floatState(){
    const t=this.time, flow=this.immersionRate.at(t),links=this.ports.get(1);
    let y=0,weighted=flow.v;
    for(const p of links){const c=.94*this.edge(p).width*speed;y+=c;weighted+=2*c*this.incoming(p,t).v;}
    const draft=corkDraft+flow.sum/corkArea;
    return {bottom:depth+weighted/y-draft,draft,force:density*gravity*corkArea*draft};
  }
  setGate(open){
    if(!Number.isFinite(open))throw RangeError('Invalid opening');
    this.gate=Math.max(0,Math.min(1,open));this.scatter(2);
  }
  brush(e,s,velocity){
    const reach=this.reaches[e];
    if(!reach || !Number.isFinite(s) || !Number.isFinite(velocity))return;
    const radius=.033;
    s=Math.max(radius,Math.min(reach.length-radius,s));
    const k={e,s,t:this.time,w:radius/speed,a:depth*Math.max(-.20,Math.min(.20,velocity))/(2*speed)};
    this.kicks.push(k);
    for(const [node,distance] of [[reach.left,s],[reach.right,reach.length-s]]){
      for(const offset of knots.map(u=>u*k.w)){
        const t=this.time+distance/speed+offset;
        if(t<=this.time+slack(t))this.scatter(node);else this.fronts.add(t,node);
      }
    }
  }
  setTilt(degrees){
    if(!Number.isFinite(degrees))throw RangeError('Invalid tilt');
    this.tilt=Math.max(-2,Math.min(2,degrees))*Math.PI/180;
    this.gravityIntegral.set(this.time,this.gravityIntegral.at(this.time).v,Math.sin(this.tilt));
    for(const n of this.ports.keys())this.scatter(n);
  }
  sample(e,s){
    const reach=this.reaches[e],t=this.time;
    const a=this.waves[2*e].at(t-s/speed), b=this.waves[2*e+1].at(t-(reach.length-s)/speed);
    const integral=this.gravityIntegral.at(t).v;
    for(const k of this.kicks)if(k.e===e){
      const plus=bump(t-k.t-(s-k.s)/speed,k.w), minus=bump(t-k.t+(s-k.s)/speed,k.w);
      a.v+=k.a*plus.v;a.d+=k.a*plus.d;b.v-=k.a*minus.v;b.d-=k.a*minus.d;a.k+=k.a*plus.k;b.k-=k.a*minus.k;
    }
    return {height:depth+a.v+b.v,velocity:speed*(a.v-b.v-speed*integral)/depth,slope:(b.d-a.d)/speed,curvature:(a.k+b.k)/(speed*speed)};
  }
  volume(){
    let result=this.restVolume+strokeArea*this.piston.at(this.time).sum-this.immersionRate.at(this.time).sum;
    for(let p=0;p<this.waves.length;p++){
      const s=this.waves[p],e=this.edge(p);
      result+=e.width*speed*(s.at(this.time).sum-s.at(this.time-e.length/speed).sum);
    }
    for(const k of this.kicks){
      const e=this.reaches[k.e],dt=this.time-k.t;
      for(const dir of [-1,1]){
        const from=dt+dir*k.s/speed,to=dt-dir*(e.length-k.s)/speed;
        result+=e.width*k.a*speed*(bumpArea(from,k.w)-bumpArea(to,k.w));
      }
    }
    return result;
  }
  inFlight(){return spillFlight.inventory(this.spill,this.time).volume;}
  caught(){return this.spill.at(this.time-spillTime).sum;}
  loads(){
    const headAt=p=>this.sample(p>>1,p%2?this.edge(p).length:0).height-depth;
    const end=headAt(this.ports.get(4)[0]),gate=this.ports.get(2);
    const before=gate.find(p=>p%2),after=gate.find(p=>!(p%2));
    return {paddle:density*gravity*strokeArea*end,gate:density*gravity*depth*this.edge(before).width*(headAt(before)-headAt(after))};
  }
  profile(e,displayLimit=Infinity){
    const reach=this.reaches[e],pts=[0,reach.length],t=this.time;
    if(this.waves[2*e].parts.length+this.waves[2*e+1].parts.length>displayLimit){
      const points=Array.from({length:displayLimit+1},(_,i)=>reach.length*i/displayLimit);
      points.sampled=true;return points;
    }
    for(let side=0;side<2;side++)for(const p of this.waves[2*e+side].parts){
      const distance=(t-p.t)*speed;
      if(distance>1e-11 && distance<reach.length-1e-11)pts.push(side?reach.length-distance:distance);
    }
    for(const k of this.kicks)if(k.e===e)for(const dir of [-1,1])for(const offset of knots.map(u=>u*k.w)){
      const s=k.s+dir*(t-k.t-offset)*speed;
      if(s>0 && s<reach.length)pts.push(s);
    }
    pts.sort((a,b)=>a-b);
    return pts.filter((s,i)=>!i||s-pts[i-1]>2e-11);
  }
}
