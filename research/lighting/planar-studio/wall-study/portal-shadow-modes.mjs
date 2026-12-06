// Measure a true finite illuminated donor through a material opening, and
// the intersection of that opening with the silhouette of a convex occluder.
// Both the receiving cosine measure and the donor's lamp measure are finite
// boundary expressions. Coefficients can describe variation across the donor.
import {dot,cross,sub,unit} from '../../../../src/cpu-geometry.js';
import {clip,moments} from './screened-donor.mjs';import {coneArea} from './spherical-triangle-area.mjs';
const scale=(a,v)=>a.map(x=>x*v),add=(a,b)=>a.map((v,i)=>v+b[i]);
function restrict(p,n,screen,poly){
 const v=sub(screen.center,p),h=dot(screen.normal,v);
 if(Math.abs(h)<2e-13)return [];
 const z=clip(poly,scale(screen.normal,Math.sign(h)),Math.abs(h));
 if(z.length<3)return [];
 const Q=screen.vertices.map(x=>sub(x,p));let P=z;
 for(const [i,x]of Q.entries()){
  const N=cross(x,Q[(i+1)%Q.length]);P=clip(P,dot(N,v)>=0?N:scale(N,-1));if(P.length<3)return [];
 }return P;
}
export function portalParts(s,p,visit){
 const {normal:n,donor:D,lamp:L,window,shell}=s,R=D.normal;
 if(!s.emitter&&dot(R,sub(D.center,L))*dot(R,sub(D.center,p))<=0)return;

 for(const Q of D.lit){
  const P0=clip(Q.map(v=>sub(v,p)),n);if(P0.length<3)continue;
  const w=window?window.polys.map(vertices=>restrict(p,n,{center:vertices.reduce((a,x)=>add(a,scale(x,1/vertices.length)),[0,0,0]),normal:window.normal,vertices},P0)):[P0];
  for(const p0 of w)if(p0.length>=3){
   const parts=shell?shell.facets.filter(f=>dot(f.normal,sub(p,f.center))>1e-13).map(f=>restrict(p,n,f,p0)):[p0];
   for(const P of parts)if(P.length>=3)visit(P);
  }
 }
}
export function portalWeights(s,p){
 const mu=[0,0,0,0,0],src=sub(s.lamp,p),wide=sub(s.wide,p),R=s.donor.normal,n=s.normal;
 portalParts(s,p,P=>{
  const A=moments(P,n,true),q=s.emitter?0:coneArea(P.map(x=>sub(x,src)))/(2*Math.PI),r=s.emitter?0:coneArea(P.map(x=>sub(x,wide)))/(2*Math.PI);
  mu[0]+=A[0];mu[1]+=q;mu[2]+=q-r;mu[3]+=dot(A.slice(1,4),R);mu[4]+=dot(A.slice(1,4),n);
 });
 return mu;
}
