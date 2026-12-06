// Intersections of the moving receiver line with all candidate silhouettes
// and depth planes. Open intervals are classified with the physical segment ray.
import {dot,sub} from '../../../../src/cpu-geometry.js';
function roots(c,b,a,emit){
 const scale=Math.max(Math.abs(c),Math.abs(b),Math.abs(a));if(!scale)return;
 c/=scale;b/=scale;a/=scale;
 if(!a){if(b)emit(-c/b);return;}
 const dis=b*b-4*a*c;
 if(dis<0)return;
 const q=-.5*(b+(b<0?-1:1)*Math.sqrt(dis));
 if(!q)emit(-b/(2*a));else{emit(q/a);emit(c/q);}
}
export function silhouetteIntervals(w,origin,axis,length,skip,domain){
 const L=w.room.lightPosition,ds=sub(origin,L),cuts=[0,length];
 function insert(t){if(t>0&&t<length)cuts.push(t);}
 for(const g of domain.groups){
  if(!g.sheet||g.bound.onPlane||skip.includes(g.owner))continue;
  for(const eq of [g.bound.behind,...g.bound.sides]){
   const v=eq.map(Number),m=Math.max(...v.map(Math.abs));if(!Number.isFinite(m)||!m)continue;
   const a=v.map(x=>x/m),b=dot(a,axis);if(b)insert(-(dot(origin,a)+a[3])/b);
  }
 }
 for(const [id,s]of w.shapes.entries()){
  if(!s.axes||skip.includes(id))continue;
  const H=s.halfSize.map(v=>v-s.radius),E=s.axes.map(a=>dot(sub(L,s.center),a)),D=s.axes.map(a=>dot(ds,a)),V=s.axes.map(a=>dot(axis,a));
  for(let mask=1;mask<8;mask++){
   const ix=[0,1,2].filter(k=>mask&(1<<k));
   for(let signs=0;signs<(1<<ix.length);signs++){
    let A0=0,A1=0,A2=0,B0=0,B1=0,C=-s.radius*s.radius;
    for(const [j,k]of ix.entries()){
     const e=E[k]-((signs>>j)&1?1:-1)*H[k];
     A0+=D[k]*D[k];A1+=2*D[k]*V[k];A2+=V[k]*V[k];B0+=e*D[k];B1+=e*V[k];C+=e*e;
    }
    roots(B0*B0-A0*C,2*B0*B1-A1*C,B1*B1-A2*C,insert);
    roots(A0+2*B0+C,A1+2*B1,A2,insert);
   }
  }
 }
 cuts.sort((a,b)=>a-b);const unique=cuts.filter((t,i)=>!i||t-cuts[i-1]>3e-13*Math.max(1,length));
 if(unique.at(-1)!==length)unique.push(length);
 const events=[0];let litAtStart,last,previous;
 const state=t=>{const p=origin.map((v,k)=>v+t*axis[k]);return !w.trace(p,sub(L,p),skip.length===1?skip[0]:-1,true);};
 for(let j=1;j<unique.length;j++){
  const t=(unique[j]+unique[j-1])/2,lit=state(t);
  if(j===1)litAtStart=lit;
  else if(last!==lit){
   let a=previous,b=t;
   for(let q=0;q<35;q++){const v=(a+b)/2;if(state(v)===last)a=v;else b=v;}
   events.push((a+b)/2);
  }
  previous=t;last=lit;
 }events.push(length);return {events,litAtStart,candidates:unique.length};
}
export function geometricShadowEvents(w,e,domain){
 const origin=e.origin.map((v,k)=>v+1e-9*(e.normals[0][k]+e.normals[1][k]));
 return silhouetteIntervals(w,origin,e.axis,e.length,e.ids,domain).events;
}
