// Compile source visibility into lit convex planar regions. Receiver clearance
// restricts the donor support to free segments; evaluation uses closed polygon
// cosine masses and finite radial layers without angular rays.
import {dot,sub,cross,unit} from '../../../../src/cpu-geometry.js';
import {shadowVolume} from '../../../../src/visibility.js';
import {projectedFootprint,partitionReceiver,split,boundsOf} from '../../../lighting/aperture-partition.js';
const add=(a,b,t)=>a.map((v,k)=>v+b[k]*t);
function boxFaces(s){
 const out=[];for(let k=0;k<3;k++)for(const sign of [-1,1]){
  const a=(k+1)%3,b=(k+2)%3;
  out.push({center:add(s.center,s.axes[k],sign*s.halfSize[k]),axisU:s.axes[a].map(v=>v*s.halfSize[a]),axisV:s.axes[b].map(v=>v*s.halfSize[b])});
 }return out;
}
function distance(w,j,p){
 const s=w.shapes[j],d=sub(p,s.center);
 if(s.axes)return Math.max(0,Math.hypot(...s.axes.map((a,k)=>Math.max(0,Math.abs(dot(d,a))-s.halfSize[k]+s.radius)))-s.radius);
 const f=w.faces[j],U=Math.hypot(...f.axisU),V=Math.hypot(...f.axisV);
 if(Math.abs(dot(f.axisU,f.axisV))>1e-12*U*V)return Math.max(Math.abs(dot(d,f.normal)),Math.hypot(...d)-U-V);
 return Math.hypot(dot(d,f.normal),Math.max(0,Math.abs(dot(d,f.axisU))/U-U),Math.max(0,Math.abs(dot(d,f.axisV))/V-V));
}
function polygonMass(p,n,f,poly){
 const V=poly.map(([x,y])=>unit(sub(add(add(f.center,f.axisU,x),f.axisV,y),p)));let sum=0;
 for(const [k,a]of V.entries()){const b=V[(k+1)%V.length],c=cross(a,b),s=Math.hypot(...c);
  if(s)sum+=Math.atan2(s,dot(a,b))*dot(n,c)/s;
 }return Math.abs(sum)/(2*Math.PI);
}
export function compileBound(w,owner,donor){
 const f=w.faces[donor],s=w.shapes[owner],L=w.room.lightPosition,U=Math.hypot(...f.axisU),V=Math.hypot(...f.axisV),D=sub(s.center,L),r=Math.hypot(...D);
 if(Math.abs(dot(f.axisU,f.axisV))>1e-12*U*V||r<=s.radius||!w.room.lampRGB.some(v=>v>0))return null;
 const masks=[],others=[];
 for(let i=0;i<w.shapes.length;i++){
  if(i===owner||i===donor)continue;others.push(i);const t=w.shapes[i];
  if(t.axes&&t.axes.every((a,j)=>Math.abs(dot(sub(L,t.center),a))<=t.halfSize[j]))return null;
  for(const rect of t.axes?boxFaces(t):[t]){
   const poly=projectedFootprint(f,shadowVolume(rect,L));if(poly)masks.push(poly);
  }
 }
 const clear=partitionReceiver(masks).filter(s=>s.lit).map(s=>({uv:s.uv,b:boundsOf(s.uv)}));
 return {owner,donor,U,V,axis:D.map(v=>v/r),sin:s.radius/r,cos:Math.sqrt(1-(s.radius/r)**2),lh:dot(f.normal,sub(L,f.center)),clear,others};
}
export function evaluateBound(w,c,p,n){
 const f=w.faces[c.donor],s=w.shapes[c.owner],L=w.room.lightPosition,h=dot(f.normal,sub(p,f.center)),zero=[0,0,0];if(h*c.lh<=0||!c.clear.length)return zero;
 const foot=add(p,f.normal,-h),delta=sub(foot,f.center),x=dot(f.dualU,delta),y=dot(f.dualV,delta),sun=sub(foot,L),D=Math.hypot(...sun),r=Math.sqrt(Math.abs(h)*D);
 let clear=Infinity;for(const id of c.others)clear=Math.min(clear,distance(w,id,p));
 if(clear<=Math.abs(h))return zero;
 const radius=Math.min(4*r,Math.sqrt((clear-Math.abs(h))*(clear+Math.abs(h)))/Math.SQRT2);
 if(x-radius/c.U>=1||x+radius/c.U<=-1||y-radius/c.V>=1||y+radius/c.V<=-1)return zero;
 const v=add(sun,c.axis,-dot(sun,c.axis)),l=Math.hypot(...v);if(!l)return zero;
 const a=v.map((t,k)=>t*c.cos/l-c.axis[k]*c.sin),cut=(p,A,b)=>split(p,dot(A,f.axisU),dot(A,f.axisV),b,0,false)[0];
 let lower=0,previous=0;
 for(const size of [Math.min(radius,r/4),Math.min(radius,r),radius]){
  let mass=0;const u=size/c.U,v=size/c.V;
  for(const q of c.clear){if(q.b[0]>=x+u||q.b[1]<=x-u||q.b[2]>=y+v||q.b[3]<=y-v)continue;
   let P=q.uv;for(const [X,Y,C]of [[1,0,u-x],[-1,0,u+x],[0,1,v-y],[0,-1,v+y]])P=split(P,X,Y,C,0,false)[0];
   P=cut(P,n,dot(n,sub(f.center,p)));P=cut(P,a,dot(a,sub(f.center,L)));
   if(P.length>=3)mass+=polygonMass(p,n,f,P);
  }
  lower+=(mass-previous)*Math.abs(c.lh)/(D+Math.SQRT2*size)**3;previous=mass;
 }
 return s.color.map((v,k)=>v*f.color[k]*w.room.lampRGB[k]*lower);
}
export function bindPlaneBounds(P,w,position){
 if(!P.planeBounds?.length)return null;
 const by=new Map();for(const q of P.planeBounds){if(!by.has(q.owner))by.set(q.owner,[]);by.get(q.owner).push(q);}
 return (c,u,v,old)=>{
  const list=by.get(c.owner);if(!list)return old;
  const [p,n]=position(w,c,u,v),sum=[0,0,0];
  for(const q of list){const b=evaluateBound(w,q,p,n);for(let k=0;k<3;k++)sum[k]+=b[k];}
  return old.map((x,k)=>Math.max(x,sum[k]));
 };
}
