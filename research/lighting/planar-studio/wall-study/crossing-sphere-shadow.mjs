// For a sphere an endpoint in front of its polar plane can be shadowed only
// inside the material section disk. Behind that plane the angular silhouette
// is sufficient. The two physical boundaries meet on the tangent circle.
import {dot,cross,unit,sub} from '../../../../src/cpu-geometry.js';
import {planeProjection} from './projected-shadow.mjs';import {clip} from './screened-donor.mjs';
const scale=(v,k)=>v.map(x=>x*k),add=(a,b)=>a.map((v,k)=>v+b[k]);
export function crossingSphere(f,p,eye,mask){
 const S=mask.shape,R=S.radius;if(!S.halfSize.every(t=>t===R))return;
 const v=sub(S.center,eye),k=dot(v,v)-R*R,a=dot(sub(S.center,f.center),f.normal),rd2=(R-a)*(R+a);
 if(!(rd2>0&&k>0))return;
 const rd=Math.sqrt(rd2),O=add(S.center,scale(f.normal,-a)),side=Math.sign(dot(sub(p,O),f.normal));if(!side)return;
 const H=add(O,scale(f.normal,side*rd)),axis=scale(f.normal,-side),A=unit(f.axisU),B=cross(axis,A),c=Math.SQRT1_2;
 return {v,level:k-dot(v,sub(p,eye)),silhouette:mask,
  disk:{projection:planeProjection(f,H,p),axis,alpha:Math.PI/4,arcs:[{v:axis,a:A,b:B,c,s:c,l:0,r:2*Math.PI}],containsLocal:w=>dot(w,axis)>=c}};
}
export function sphereCells(P,first,partials,f,p){
 const rest=[],splits=[];for(const {eye,mask}of partials){const s=crossingSphere(f,p,eye,mask);if(s)splits.push(s);else rest.push(mask);}
 let pieces=[{P,first}];
 for(const s of splits){
  pieces=pieces.flatMap(({P,first})=>{
   const x=P.map(q=>dot(s.v,q)-s.level);if(x.every(v=>v>=0))return [{P,first:[...first,s.silhouette]}];
   if(x.every(v=>v<=0))return [{P,first:[...first,s.disk]}];
   return [[clip(P,s.v,s.level),s.silhouette],[clip(P,scale(s.v,-1),-s.level),s.disk]].filter(([P])=>P.length>=3).map(([P,mask])=>({P,first:[...first,mask]}));
  });
 }
 return {pieces,rest};
}
