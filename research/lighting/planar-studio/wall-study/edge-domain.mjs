// Open segments shared by two finite rectangular sheets. Each returned side
// faces the other sheet in the local wedge.
import {dot,sub,unit} from '../../../../src/cpu-geometry.js';
import {bindIncidence,compileIncidence} from '../../../../src/optical-incidence.js';
const plus=(p,v,s)=>p.map((x,k)=>x+s*v[k]);
export function edgeDomains(w,oblique=false){
 const points=w.faces.map(f=>[[-1,-1],[1,-1],[1,1],[-1,1]].map(([u,v])=>plus(plus(f.center,f.axisU,u),f.axisV,v))),out=[];
 for(let i=0;i<points.length;i++)for(let j=i+1;j<points.length;j++){
  const A=w.faces[i],B=w.faces[j];const cosine=dot(A.normal,B.normal);if(oblique?Math.abs(cosine)>1-1e-9:Math.abs(cosine)>1e-9)continue;
  for(let k=0;k<4;k++)for(let m=0;m<4;m++){
   const a=points[i][k],b=points[i][(k+1)%4],c=points[j][m],d=points[j][(m+1)%4],axis=unit(sub(b,a)),L=Math.hypot(...sub(a,b));
   if(Math.abs(dot(axis,unit(sub(d,c))))<1-1e-11)continue;
   const ac=sub(c,a),v=dot(ac,axis);if(Math.hypot(...plus(ac,axis,-v))>1e-8)continue;
   const e=dot(sub(d,a),axis),left=Math.max(0,Math.min(v,e)),right=Math.min(L,Math.max(v,e));if(right-left<1e-5)continue;
   const origin=plus(a,axis,left),length=right-left,ds=[i,j].map((id,s)=>w.faces[id].normal.map(x=>x*Math.sign(dot(w.faces[id].normal,sub(w.faces[s?i:j].center,origin)))));
   const tangent=[i,j].map((id,k)=>{const v=sub(w.faces[id].center,origin);return unit(plus(v,axis,-dot(v,axis)));});
   const depth=[i,j].map((id,k)=>2*dot(sub(w.faces[id].center,origin),tangent[k]));
   const H=.18*Math.min(length,...depth);if(H<=1e-6||ds.some(x=>Math.hypot(...x)<.5))continue;
   const center=plus(origin,axis,length*.51);
   // Skip multiply incident joints until their wedge is identified explicitly.
   if(w.faces.some((f,id)=>id!==i&&id!==j&&Math.abs(dot(f.normal,sub(center,f.center)))<1e-8&&[f.dualU,f.dualV].every(q=>Math.abs(dot(q,sub(center,f.center)))<1+1e-8)))continue;
   out.push({ids:[i,j],signs:ds.map((n,k)=>Math.sign(dot(n,w.faces[k?j:i].normal))),normals:ds,axis,origin,length,H,depth,tangent,cosine:Math.max(-1,Math.min(1,dot(tangent[0],tangent[1])))});
  }
 }
 return out;
}
// A disconnected patch on a sheet restricts a joint only inside its actual
// transverse support. Intersect each dark convex polygon with the edge strip.
export function availableDepth(P,w,c){
 let depth=c.H;
 for(let k=0;k<2;k++){
  const id=c.ids[k],f=w.faces[id];
  for(const poly of P.dark[id][Number(c.signs[k]<0)]){
   let uv=poly.map(([u,v])=>{
    const d=sub(plus(plus(f.center,f.axisU,u),f.axisV,v),c.origin);
    return [dot(d,c.axis),dot(d,c.tangent?.[k]??c.normals[1-k])];
   });
   for(const [index,offset,sign]of [[0,0,1],[0,c.length,-1],[1,0,1]]){
    const inside=[];for(let j=0;j<uv.length;j++){
     const a=uv[j],b=uv[(j+1)%uv.length],A=sign*(a[index]-offset),B=sign*(b[index]-offset);
     if(A>=0)inside.push(a);
     if((A<0&&B>0)||(B<0&&A>0)){const t=A/(A-B);inside.push(a.map((x,l)=>x+t*(b[l]-x)));}
    }uv=inside;
   }
   if(uv.length)depth=Math.min(depth,...uv.map(p=>p[1]));
  }
 }
 return depth;
}
export function shadowEvents(w,c,domain){
 const {length:L,origin,axis,normals}=c,samples=[0,L],light=w.room.lightPosition;
 if(!w.room.lampRGB.some(v=>v!==0))return samples;
 // A projected sheet boundary is affine along the physical edge.
 for(const g of domain.groups){
  if(!g.sheet||g.bound.onPlane||c.ids.includes(g.owner))continue;
  for(const eq of [g.bound.behind,...g.bound.sides]){
   const f=eq.map(Number),scale=Math.max(...f.map(Math.abs));if(!Number.isFinite(scale)||!scale)continue;
   const v=f.map(x=>x/scale),s=dot(axis,v);if(!s)continue;const t=-(dot(origin,v)+v[3])/s;if(t>0&&t<L)samples.push(t);
  }
 }
 // Rounded-shadow intervals are bracketed using the existing native ray test.
 for(let i=1;i<128;i++)samples.push(L*i/128);samples.sort((a,b)=>a-b);
 const out=[0],actual=t=>{const p=plus(origin,axis,t),q=p.map((v,k)=>v+1e-9*(normals[0][k]+normals[1][k])),d=sub(light,q);return !!w.trace(q,d,-1,true);};
 const mid=[];for(let j=1;j<samples.length;j++)if(samples[j]-samples[j-1]>1e-11)mid.push(.5*(samples[j]+samples[j-1]));
 let last=actual(mid[0]);for(let j=1;j<mid.length;j++){const next=actual(mid[j]);if(next!==last){let a=mid[j-1],b=mid[j];for(let it=0;it<40;it++){const u=(a+b)/2;if(actual(u)===last)a=u;else b=u;}if((a+b)/2-out.at(-1)>1e-9)out.push(.5*(a+b));}last=next;}
 return [...out,L];
}
export const sourceDomain=w=>bindIncidence(compileIncidence(w.shapes),w.room.lightPosition);
