// Between two flat faces a fillet is a circular cylinder. Its normal and
// longitudinal coordinate determine both its position and its light horizon.
// A finite light corner crosses that horizon at A cos(t)+B sin(t)=radius.
import {along,dot,minus,plus,times,unit} from './region-geometry.js';
import {refineSourceRegion} from './source-region-refinement.js';

export function cylindricalSourceRegions(s,face,l,sample,branch,work){
  const mask=face&7,k=[0,1,2].find(k=>!(mask&(1<<k))),a=(k+1)%3,b=(k+2)%3;
  const radius=-s.r,core=s.half.map(h=>h-radius),axes=s.v;
  const A=times(axes[a],(face&(8<<a))?-1:1),B=times(axes[b],(face&(8<<b))?-1:1);
  const origin=along(along(s.c,A,core[a]),B,core[b]),breaks=[0,1];
  function horizon(q){
    const delta=minus(q,origin),x=dot(delta,A),y=dot(delta,B),h=Math.hypot(x,y);
    if(h<=radius)return;
    const phi=Math.atan2(y,x),alpha=Math.acos(radius/h);
    for(const t of [phi-alpha,phi+alpha]){
      if(t<=0 || t>=Math.PI/2)continue;
      breaks.push(Math.sin(t)/(Math.cos(t)+Math.sin(t)));
    }
  }
  for(const p of l.lamp.v)horizon(p);
  if(l.gate)for(const p of l.gate.v)horizon(p);
  breaks.sort((a,b)=>a-b);
  const ends=breaks.filter((v,i)=>!i || v>breaks[i-1]+1e-8);
  function surface([u,v]){
    const n=unit(plus(times(A,1-v),times(B,v)));
    return {p:along(along(origin,axes[k],u*core[k]),n,radius),n};
  }
  const read=({p,n})=>sample(p,n),emit=(e,a,b)=>branch(e,0,1,a,b);
  function visit(i,j){
    if(j-i>1){
      const m=(i+j)>>1,left=visit(i,m),right=visit(m,j);
      return left===right?left:emit({u:0,v:1,c:-ends[m]},left,right);
    }
    const lo=ends[i],hi=ends[j],poly=[[-1,lo],[1,lo],[1,hi],[-1,hi]];
    const center=read(surface([0,(lo+hi)/2]));
    return refineSourceRegion(poly,surface,read,center,emit,1,work);
  }
  work.cylindricalMaterialCharts=(work.cylindricalMaterialCharts??0)+1;
  return visit(0,ends.length-1);
}
