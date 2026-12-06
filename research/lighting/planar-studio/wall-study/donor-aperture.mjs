// Finite edge formula for the cosine measure of a donor left visible by a
// nearer rectangle. Receiver-local z is constant, and the donor is cut by
// the horizon and nearer plane once during compilation.
import {dot,cross,sub,unit} from '../../../../src/cpu-geometry.js';
const tau=2*Math.PI,quad=[[-1,-1],[1,-1],[1,1],[-1,1]];
function slice(poly,z,side){
 const out=[];for(let i=0;i<poly.length;i++){const a=poly[i],b=poly[(i+1)%poly.length],p=(a[2]-z)*side,q=(b[2]-z)*side;
  if(p>=0)out.push(a);if(p*q<0){const t=p/(p-q);out.push(a.map((v,k)=>v+t*(b[k]-v)));}}
 return out;
}
export function donorGeometry(w,g){
 const f=w.faces[g.owner],U=unit(f.axisU),V=unit(cross(g.n,U));
 const corners=face=>quad.map(([u,v])=>{const d=face.center.map((x,k)=>x+u*face.axisU[k]+v*face.axisV[k]-f.center[k]);return [dot(d,U),dot(d,V),dot(d,g.n)];});
 const near=corners(w.faces[g.id]);const donors=[];
 for(const [id,face]of w.faces.entries()){
  if(id===g.owner||id===g.id)continue;const poly=slice(corners(face),0,1);
  if(poly.length<3||poly.every(v=>v[2]<1e-10))continue;
  const front=slice(poly,g.h,-1),back=slice(poly,g.h,1);if(front.length<3&&back.length<3)continue;
  donors.push({id,front:front.length>=3?front:[],back:back.length>=3&&!back.every(v=>Math.abs(v[2]-g.h)<1e-10)?back:[]});
 }
 return {owner:g.owner,sign:g.sign,center:f.center,U,V,near,donors};
}
function angular(poly,x,y){
 if(poly.length<3)return null;const r=poly.map(v=>[v[0]-x,v[1]-y,v[2]]);
 const normal=cross(sub(r[1],r[0]),sub(r[2],r[0])),w=dot(normal,r[0]);
 if(Math.abs(w)<=1e-15*Math.hypot(...normal))return null;if(w<0)r.reverse();
 const edges=[];for(let i=0;i<r.length;i++){const a=r[i],b=r[(i+1)%r.length],h=cross(a,b),len=Math.hypot(...h);if(len>0)edges.push({a,b,h,len});}
 return edges;
}
function measure(edges){
 let m=0;for(const {a,b,h,len}of edges??[])m+=h[2]*Math.atan2(len,dot(a,b))/len;return m/tau;
}
function contribution(edges,other,second){
 let m=0;
 for(const {a,b,h,len}of edges){
  let l=0,r=1,shared=false;
  for(const rim of other){
   const aa=dot(rim.h,a),bb=dot(rim.h,b),eps=3e-14*rim.len*Math.max(Math.hypot(...a),Math.hypot(...b));
   if(Math.max(Math.abs(aa),Math.abs(bb))<eps){if(second&&dot(rim.h,h)>0)shared=true;continue;}
   if(aa<0&&bb<0){r=-1;break;}
   if(aa<0)l=Math.max(l,aa/(aa-bb));else if(bb<0)r=Math.min(r,aa/(aa-bb));if(l>=r)break;
  }
  if(l>=r||shared)continue;
  const A=l?a.map((v,k)=>v+l*(b[k]-v)):a,B=r<1?a.map((v,k)=>v+r*(b[k]-v)):b;
  m+=h[2]/len*Math.atan2((r-l)*len,dot(A,B));
 }return m/tau;
}
export function projectedDonors(g,p,ids){
 const d=sub(p,g.center),x=dot(d,g.U),y=dot(d,g.V),near=angular(g.near,x,y),result=[];
 for(const id of ids){
  const s=g.donors[id],front=angular(s.front,x,y),back=angular(s.back,x,y),full=measure(front)+measure(back);
  const overlap=back&&near?contribution(back,near,false)+contribution(near,back,true):0;
  result.push(Math.max(0,full-Math.max(0,overlap)));
 }return result;
}
function mode(a,u,v){const U=[1,u,2*u*u-1,u*(4*u*u-3)],V=[1,v,2*v*v-1,v*(4*v*v-3)];let q=0,j=0;for(const x of U)for(const y of V)q+=x*y*a[j++];return q;}
export function bindDonorApertures(P,w){
 const desc=P.donorApertures;if(!desc?.patches.length)return null;const pads=new Map(desc.patches.map(c=>[c.id,c]));
 return (c,u,v,parts)=>{
  if(c.overlapId==null)return null;const [l,r,b,t]=c.bounds,x=(l+r+u*(r-l))/2,y=(b+t+v*(t-b))/2,f=w.faces[c.owner],p=f.center.map((v,k)=>v+x*f.axisU[k]+y*f.axisV[k]),sum=[0,0,0];
  const cache=new Map();
  function add(ch,wt){
   const patch=pads.get(ch.overlapId);if(!patch)return;const g=desc.geometry[patch.g],z=cache.get(patch.g)??new Map();cache.set(patch.g,z);
   const need=patch.channels.filter(q=>!z.has(q.donor)).map(q=>q.donor);if(need.length){const a=projectedDonors(g,p,need);need.forEach((id,i)=>z.set(id,a[i]));}
   const [L,R,B,T]=P.overlapPatches[ch.overlapId].bounds,U=(2*x-L-R)/(R-L),V=(2*y-B-T)/(T-B);
   for(const q of patch.channels){const a=wt*(z.get(q.donor)-mode(q.poly,U,V));for(let k=0;k<3;k++)sum[k]+=a*q.amp[k];}
  }if(parts)for(const [ch,,,wt]of parts)add(ch,wt);else add(c,1);return sum;
 };
}
