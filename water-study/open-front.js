// The entropy solution of one planar discontinuity in the nonlinear hydrostatic
// mass and momentum law on a flat bed. All intervals live in xi=(x-x0)/t.
import {gravity as standardGravity,waveSpeed,pressureFlux} from './hydrostatic.js';
export function planarFront(left,right,gravity=standardGravity){
  for(const s of [left,right])if(!(s.h>=0) || ![s.h,s.u,s.v??0].every(Number.isFinite))throw RangeError('Invalid water state');
  if(!(gravity>0)||!Number.isFinite(gravity))throw RangeError('Invalid gravity');
  const c=h=>waveSpeed(h,gravity);
  const L={...left,v:left.v??0},R={...right,v:right.v??0};
  const vacuum={h:0,u:0,v:0};
  const crestL=L.u+2*c(L.h),crestR=R.u-2*c(R.h);
  const empty=!(L.h&&R.h)||crestL<=crestR;
  function jump(h,h0){
    if(h<=h0)return 2*(c(h)-c(h0));
    // For quadratic pressure the secant slope equals the derivative at the midpoint.
    const secant=pressureFlux(h+h0,gravity)/(h+h0);
    return (h-h0)*Math.sqrt(secant/(h*h0));
  }
  let hm=0,um=0;
  if(!empty){
    // Rarefactions follow an invariant and shocks obey mass and momentum jump conditions.
    const residual=h=>jump(h,L.h)+jump(h,R.h)+R.u-L.u;
    let lo=0,hi=Math.max(L.h,R.h);
    while(residual(hi)<0)hi*=2;
    for(let i=0;i<75;i++){const mid=(hi+lo)/2;if(residual(mid)>0)hi=mid;else lo=mid;}
    hm=(hi+lo)/2;um=(L.u+R.u+jump(hm,R.h)-jump(hm,L.h))/2;
  }
  function branch(s,dir){
    if(!s.h)return [];
    if(hm>s.h*(1+2e-15)){
      const wave=s.u+dir*Math.sqrt(gravity*hm*(hm+s.h)/(2*s.h));
      return [wave,wave];
    }
    const outer=s.u+dir*c(s.h);
    const edge=hm?um+dir*c(hm):s.u-dir*2*c(s.h);
    return dir<0?[outer,edge]:[edge,outer];
  }
  const l=branch(L,-1),r=branch(R,1);
  const knots=[...new Set([...l,...(empty?[]:[um]),...r])].sort((a,b)=>a-b);
  function fan(s,xi,dir){
    const K=s.u-dir*2*c(s.h),cs=dir*(xi-K)/3;
    return {h:cs*cs/gravity,u:(K+2*xi)/3,v:s.v};
  }
  function sample(xi){
    if(l.length && xi<l[0])return L;
    if(l.length && xi<l[1])return fan(L,xi,-1);
    if(r.length && xi>=r[1])return R;
    if(r.length && xi>=r[0])return fan(R,xi,1);
    return empty?vacuum:{h:hm,u:um,v:xi<um?L.v:R.v};
  }
  // h, hu and hv are at most cubic in xi in every open fan.
  function inventory(a,b,t){
    if(b<a||t<0)throw RangeError('Invalid region or time');
    const cuts=[a,...knots.map(v=>v*t).filter(x=>x>a&&x<b),b];
    if(t===0 && a<0&&b>0)cuts.splice(1,0,0);
    const total={volume:0,momentum:0,transverse:0};
    for(let i=1;i<cuts.length;i++){
      const half=(cuts[i]-cuts[i-1])/2,mid=cuts[i-1]+half;
      for(const sign of [-1,1]){
        const x=mid+sign*half/Math.sqrt(3),s=t?sample(x/t):(x<0?L:R);
        total.volume+=half*s.h;total.momentum+=half*s.h*s.u;total.transverse+=half*s.h*s.v;
      }
    }
    return total;
  }
  return {knots,sample,inventory,middleDepth:hm};
}
