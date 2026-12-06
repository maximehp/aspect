// Diffuse response near a finite fillet end. The tangential coordinate follows
// the two endpoints and widens with the tangent distance of the round shoulder.
import {dot,sub,unit} from '../../../../src/cpu-geometry.js';
export const poly=(x,n)=>{const v=[1];if(n)v.push(x);for(let i=2;i<=n;i++)v.push(2*x*v[i-1]-v[i-2]);return v;};
const fall=x=>x<=0?1:x>=1?0:(1-x)**3*(1+3*x+6*x*x);
export function frame(c,f){
 const mid=c.ends[0].map((x,k)=>(x+c.ends[1][k])/2+c.gap*c.e[k]),tangent=unit(sub(c.ends[1],c.ends[0])),a=.5*Math.hypot(...sub(c.ends[1],c.ends[0]));
 const rad=c.radius,R=4*Math.max(Math.hypot(...c.A),Math.hypot(...c.B),rad);
 const rows=[f.dualU,f.dualV].map(v=>[dot(sub(mid,f.center),v),dot(c.e,v),dot(tangent,v)]);
 return {owner:c.owner,solid:c.id,sign:c.sign,center:f.center,axisU:f.axisU,axisV:f.axisV,mid,tangent,e:c.e,gap:c.gap,r:rad,a,R,rows};
}
function interval(c,s){
 const h=s+c.gap,scale=.08*c.r+h+Math.sqrt(h*(h+2*c.r)),T=4*c.a+5*c.r+2*h;
 let lo=-T,hi=T;
 for(const [o,n,d]of c.rows){
  if(Math.abs(d)<1e-11){if(Math.abs(o+n*s)>1+1e-9)return null;continue;}
  const L=(-1-o-n*s)/d,H=(1-o-n*s)/d;
  lo=Math.max(lo,Math.min(L,H));hi=Math.min(hi,Math.max(L,H));
 }
 if(hi<=lo)return null;
 const map=t=>.35*t/T+.65*(Math.atan((t-c.a)/scale)+Math.atan((t+c.a)/scale))/Math.PI;
 return {lo,hi,T,map,low:map(lo),high:map(hi)};
}
export function at(c,u,v){
 const s=c.r*Math.expm1(.5*(u+1)*Math.log1p(Math.sqrt(c.R/c.r)))**2,z=interval(c,s);
 if(!z)return null;const y=(z.high+z.low+v*(z.high-z.low))/2;
 let a=z.lo,b=z.hi;for(let i=0;i<46;i++){const t=.5*(a+b);if(z.map(t)<y)a=t;else b=t;}
 return c.mid.map((x,k)=>x+c.e[k]*s+.5*(a+b)*c.tangent[k]);
}
export function bindCaps(P){
 if(!P.capFields?.length)return null;
 const anchors=new Map((P.capAnchors??[]).map(a=>[a.id,a]));
 const by=new Map();for(const c of P.capFields){const key=2*c.owner+Number(c.sign<0);if(!by.has(key))by.set(key,[]);by.get(key).push(c);}
 return (chart,u,v,parts)=>{
  const panels=by.get(2*chart.owner+Number(chart.sign<0));if(!panels||chart.axes)return null;
  const [l,r,b,t]=chart.bounds,x=(l+r+u*(r-l))/2,y=(b+t+v*(t-b))/2,f=panels[0].center?panels[0]:P.room.rectangles[chart.owner],p=f.center.map((q,k)=>q+x*f.axisU[k]+y*f.axisV[k]);
  const rgb=[0,0,0];let none=1,total=0;
  for(const c of panels){
    const q=sub(p,c.mid),s=Math.max(0,dot(q,c.e));if(s>=c.R)continue;const T=dot(q,c.tangent),z=interval(c,s);if(!z||T<z.lo-1e-10||T>z.hi+1e-10)continue;
    const U=2*Math.log1p(Math.sqrt(s/c.r))/Math.log1p(Math.sqrt(c.R/c.r))-1,V=2*(z.map(T)-z.low)/(z.high-z.low)-1;
    const weight=fall((s/c.R-.5)*2)*fall((Math.abs(T)/z.T-.55)/.45);
    if(!weight)continue;none*=1-weight;total+=weight;const A=poly(U,c.du),B=poly(V,c.dv);let i=0;
    const val=[0,0,0];for(const a of A)for(const b of B)for(let k=0;k<3;k++)val[k]+=a*b*c.coeff[i++];
    for(let k=0;k<3;k++)rgb[k]+=weight*(c.amplitude?c.amplitude[k]*Math.sinh(val[k])**2:val[k]);
  }
  if(!total)return null;
  if(panels[0].amplitude){
   function subtract(g,weight){
    const q=anchors.get(g.overlapId);if(!q)throw Error('Missing cap anchor');
    const [l,r,b,t]=q.bounds,A=poly((2*x-l-r)/(r-l),q.degree),B=poly((2*y-b-t)/(t-b),q.degree);
    let i=0;for(const a of A)for(const b of B)for(let k=0;k<3;k++)rgb[k]-=total*weight*a*b*q.coeff[i++];
   }
   if(parts)for(const [g,,,w]of parts)subtract(g,w);else subtract(chart,1);
  }
  return rgb.map(v=>v*(1-none)/total);
 };
}
