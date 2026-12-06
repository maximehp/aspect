// A star primitive on the true donor plane converts arbitrary native shadow
// contours into a boundary integral of radiance. The lamp supply is integrated
// radially in angular coordinates. No chart or polygon approximates a fillet.
import {dot,cross,sub} from '../../../../src/cpu-geometry.js';import {gauss} from './sphere-measure.mjs';
const add=(a,b,s)=>a.map((x,k)=>x+s*b[k]),len=x=>Math.hypot(...x);
export function weightedLamp(f,p,n,lamp,order=14){
 const h0=dot(sub(f.center,p),f.normal),a=Math.abs(h0),m=f.normal.map(x=>Math.sign(h0)*x),source=sub(lamp,add(p,m,a)),height=Math.abs(dot(source,m)),S2=dot(source,source),rule=gauss(order);
 return (P,l,r)=>{
  let flux=0;for(const [node,weight]of rule){
   const t=l+(r-l)*node,z=P[0].map((v,k)=>v+t*(P[1][k]+t*P[2][k])),d=P[1].map((v,k)=>v+2*t*P[2][k]),ax=dot(z,m),off=z.map((v,k)=>v-ax*m[k]),radius=len(off);if(radius<1e-18)continue;
   const e=off.map(x=>x/radius),theta=Math.atan2(radius,ax),b=dot(e,source),gamma=dot(n,m),delta=dot(n,e),angular=dot(m,cross(z,d))/(radius*radius);
   // Split at closest approach to the lamp along the material meridian.
   const spread=Math.sqrt(Math.max(0,S2-b*b)),cuts=[0,theta];for(const s of [b-spread,b,b+spread]){const angle=Math.atan2(s,a);if(angle>0&&angle<theta)cuts.push(angle);}cuts.sort((a,b)=>a-b);
   let prim=0;for(let j=1;j<cuts.length;j++){
    const width=cuts[j]-cuts[j-1];for(const [x,w]of rule){const u=cuts[j-1]+x*width,s=Math.sin(u),c=Math.cos(u),z=a*s/c;
     prim+=w*width*(gamma*c+delta*s)*s*height/((z-b)**2+spread**2)**1.5;
    }
   }flux+=weight*(r-l)*prim*angular/Math.PI;
  }return flux;
 };
}
