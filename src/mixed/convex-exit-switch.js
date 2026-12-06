// The straight line in the unfolded convex solid carries the *original*
// uncertainty through each reflection. A choice between exit faces is the
// minimum of positive outward plane depths. Only faces whose depth interval
// overlaps the first exit are operands of the prepared choice.
import {along,dot,minus,reflect,times,unit} from './region-geometry.js';
import {dielectric} from '../optical-operations.js';

export function convexExitSwitch(faces,medium,bank,domain,options,entry,stats,chord,fresnel){
  const {point,direction,pointRadius,directionRadius}=domain,{supplyBound,tolerance,limit}=options;
  const length=v=>Math.hypot(...v),ior=entry.mat[3],sigma=Math.min(...medium.sigma);
  const vertices=faces.flatMap(f=>f.v),extent=point.map((_,k)=>Math.max(...vertices.map(v=>v[k]))-Math.min(...vertices.map(v=>v[k])));
  const diameter=length(extent),legs=[];
  const unreachable=Symbol();
  let ports=0,remainingGain=0,reason;
  function build(previous,o,d,start,startRadius,prevLo,prevHi,R,depth){
    const gain=R*Math.exp(-sigma*prevLo);
    if(gain*supplyBound<=tolerance){remainingGain=Math.max(remainingGain,gain);return {done:true};}
    if((stats.exitStates??0)>=limit){reason='convex exit state budget';return;}
    stats.exitStates=(stats.exitStates??0)+1;
    const pad=4e-12*(1+length(o)+prevHi+diameter)*(1+depth);
    const pr=pointRadius+pad,dr=directionRadius+pad,possible=[];
    let cap=prevHi+diameter+pad,lower=prevLo;
    for(const face of faces){
      const n=unit(face.n),g=dr-dot(n,d),h=dot(minus(face.c,o),n)+pr;
      stats.hullConstraints=(stats.hullConstraints??0)+1;
      if(g<0)cap=Math.min(cap,-h/g+pad);else if(g>0)lower=Math.max(lower,-h/g-pad);
      else if(h<0)return unreachable;
    }
    if(cap<lower)return unreachable;
    for(const exit of faces){
      if(exit===previous)continue;
      stats.faceTests++;
      const n=unit(exit.n),c=dot(d,n),h=dot(minus(exit.c,o),n);
      if(c+dr<=0)continue;
      // h = t * (d dot n). t is nonnegative accumulated optical travel.
      const lo=Math.max(lower,(h-pr)/(c+dr));
      const hi=c>dr?(h+pr)/(c-dr):Infinity;
      if(c>dr)cap=Math.min(cap,hi+pad);
      if(hi+pad>=lo)possible.push({exit,n,c,lo:Math.max(prevLo,lo-pad),hi:hi+pad});
    }
    const candidates=possible.filter(v=>v.lo<=cap);
    if(!candidates.length)return unreachable;
    const node={choices:[]};
    for(const a of candidates){
      const {exit,n,c,lo}=a,hi=Math.min(a.hi,cap),mid=(hi+lo)/2;
      const center=along(o,d,mid),q=along(center,n,dot(minus(exit.c,center),n));
      // Orthogonal projection onto this known exit plane is nonexpansive.
      const qr=pr+hi*dr+(hi-lo)/2+pad,law=fresnel(ior,c,dr);
      if(!law.tir && c-dr<=0){reason='unbounded exit refraction';return;}
      const startLeg=legs.length,startPort=ports;
      const port={exit,n,nominalPoint:q,nominalIncident:d,pointRadius:qr,tir:law.tir,
        exteriorGain:R*Math.exp(-sigma*lo)*ior**2,index:law.tir?-1:ports++};
      node.choices.push(port);legs.push(port);
      const nextOrigin=along(o,n,2*dot(minus(exit.c,o),n));
      port.next=build(exit,nextOrigin,reflect(d,n),q,qr,lo,hi,R*law.R,depth+1);
      if(port.next===unreachable){
        legs.length=startLeg;ports=startPort;node.choices.pop();
        stats.emptyExitBranches=(stats.emptyExitBranches??0)+1;
      }else if(!port.next)return;
    }
    if(!node.choices.length)return unreachable;
    node.scatter=chord(bank,medium,start,d,Math.min(diameter,cap-prevLo)+pad,startRadius,dr,stats);
    if(node.choices.length>1)stats.exitSwitches=(stats.exitSwitches??0)+1;
    return node;
  }
  const root=build(entry,point,unit(direction),point,pointRadius,0,0,1,0);
  if(!root || root===unreachable)return {reason:reason??'empty unfolded exit interval',stats};
  function evaluate(p,d,exterior,work){
    d=unit(d);
    if(length(minus(p,point))>pointRadius+2e-12 || length(minus(d,unit(direction)))>directionRadius+2e-12 ||
      Math.abs(dot(unit(entry.n),minus(p,entry.c)))>2e-6 ||
      entry.sides.some((n,i)=>dot(n,minus(p,entry.v[i])) < -2e-12*length(n)))return;
    let node=root,activeIntervals=0,exteriorReads=0;
    const rgb=[0,0,0],w=[1,1,1];
    while(!node.done){
      let hit,t=Infinity;
      for(const a of node.choices){
        if(work)work.exitDepths=(work.exitDepths??0)+1;
        const c=dot(a.n,d);if(c<=0)continue;
        // The previous hit lies inside the convex solid. At an exact ridge
        // the other outgoing plane is at zero distance after reflection.
        const v=Math.max(0,dot(minus(a.exit.c,p),a.n)/c);
        if(v<t || v===t && a.exit.i<hit.exit.i){hit=a;t=v;}
      }
      if(!hit)return;
      if(work)work.solidInterfaces++;
      const local=node.scatter.evaluate(p,d,t,work),q=along(p,d,t),law=dielectric(d,hit.n,1,ior);
      activeIntervals+=local.active;
      for(let k=0;k<3;k++){rgb[k]+=w[k]*local.rgb[k];w[k]*=Math.exp(-medium.sigma[k]*t);}
      if(law.transmitted && !hit.tir){
        const g=w.map(x=>x*ior**2*law.T),L=exterior(hit.exit.i,q,law.transmitted,hit.index,g);
        if(!L)return;
        for(let k=0;k<3;k++)rgb[k]+=g[k]*L[k];
        exteriorReads++;
      }
      for(let k=0;k<3;k++)w[k]*=law.R;
      d=law.reflected;p=q;node=hit.next;
    }
    return {rgb,exteriorReads,activeIntervals};
  }
  return {legs,stats,tolerance,remainingGain,remainder:remainingGain*supplyBound,evaluate};
}
