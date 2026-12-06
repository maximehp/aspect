// Map native shadow arcs between an illuminating point and a receiving point
// through a common true plane. In receiver angle a mapped arc is z / |z|,
// z = A*(c*v+s*a*cos(t)+s*b*sin(t)). Vector area is a rational line integral.
import {dot,cross,unit,sub} from '../../../../src/cpu-geometry.js';
import {greatArc,angularWindow,silhouetteBoundary} from './rounded-window.mjs';
import {hitRoundedBox} from '../../../../src/rounded-intersection.js';
import {gauss} from './sphere-measure.mjs';
import {moments} from './screened-donor.mjs';
const pi=Math.PI,len=v=>Math.hypot(...v),scale=(a,s)=>a.map(x=>s*x),add=(a,b)=>a.map((x,k)=>x+b[k]),identity=v=>v;
export const atEye={map:identity,inv:identity};
export function planeProjection(f,from,to){
 const d=sub(from,to),a=dot(sub(f.center,from),f.normal),b=dot(sub(f.center,to),f.normal);
 if(!a||!b||a*b<=0)throw Error('Shadow transport needs two points on the same side of the donor');
 return {map:v=>add(v,scale(d,dot(f.normal,v)/a)),inv:v=>add(v,scale(d,-dot(f.normal,v)/b))};
}
const val=(C,t)=>C.reduceRight((a,b)=>a*t+b,0),norm2=P=>{const D=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)D[i+j]+=dot(P[i],P[j]);return D;};
function roots(C,l=-1,r=1){
 const size=Math.max(...C.map(Math.abs));if(!size)return [];let a=C.map(x=>x/size);
 while(a.length>1&&Math.abs(a.at(-1))<1e-14)a.pop();if(a.length===1)return [];
 if(a.length===2){const x=-a[0]/a[1];return x>l&&x<r?[x]:[];}
 const crit=roots(a.slice(1).map((x,i)=>x*(i+1)),l,r),cuts=[l,...crit,r],out=crit.filter(x=>Math.abs(val(a,x))<2e-13);
 for(let i=1;i<cuts.length;i++){
  let L=cuts[i-1],H=cuts[i],lo=val(a,L),hi=val(a,H);if(lo*hi>=0)continue;
  for(let j=0;j<46;j++){const m=(L+H)/2,v=val(a,m);if(v*lo>0)L=m;else H=m;}out.push((L+H)/2);
 }return out;
}
const at=(P,t)=>P[0].map((v,k)=>v+t*(P[1][k]+t*P[2][k]));
function spans(g,A){
 const num=Math.ceil((g.r-g.l)/(pi/2)),out=[];
 for(let j=0;j<num;j++){
  const t=g.l+(j+.5)*(g.r-g.l)/num,T=Math.tan((g.r-g.l)/(4*num)),a=Math.cos(t),b=Math.sin(t);
  const c=A.map(scale(g.v,g.c)),e=A.map(scale(g.a.map((v,k)=>a*v+b*g.b[k]),g.s)),f=A.map(scale(g.b.map((v,k)=>a*v-b*g.a[k]),g.s));
  out.push([add(c,e),scale(f,2*T),scale(sub(c,e),T*T)]);
 }return out;
}
function intersections(P,B,g){
 const X=P.map(B.inv),Z=X.map(v=>dot(v,g.v));if(!g.c)return roots(Z);
 const D=norm2(X).map(x=>-g.c*g.c*x);for(let i=0;i<3;i++)for(let j=0;j<3;j++)D[i+j]+=Z[i]*Z[j];
 return roots(D).filter(x=>val(Z,x)*g.c>=-1e-13);
}
const rule=gauss(32);
function rational(P,l,r,n){
 // Gauss is exact on the degree-62 numerator obtained by replacing 1/D
 // with its degree-15 geometric polynomial in D (degree four in t).
 // Bound the error of BOTH positive integrals of the remainder.
 const m=(l+r)/2,h=(r-l)/2,A=at(P,m),B=scale(add(P[1],scale(P[2],2*m)),h),C=scale(P[2],h*h);
 const D=norm2([A,B,C]),eta=D.slice(1).reduce((s,x)=>s+Math.abs(x),0)/D[0];
 if(eta>.175&&h>2e-13){const a=rational(P,l,m,n),b=rational(P,m,r,n);return [a[0]+b[0],a[1]+b[1],a[2]+b[2]];}
 if(eta>=1)throw Error('Degenerate projective shadow ray');
 const Y=[dot(n,cross(A,B)),2*dot(n,cross(A,C)),dot(n,cross(B,C))];let v=0;
 for(const [x,w]of rule){const t=2*x-1;v+=2*w*val(Y,t)/val(D,t);}
 return [v,4*Y.reduce((s,x)=>s+Math.abs(x),0)*eta**16/(D[0]*(1-eta)),1];
}
function corresponding(g,w){
 const gap=dot(w,g.v)-g.c;if(Math.abs(gap)>1e-12)return false;
 let t=Math.atan2(dot(w,g.b),dot(w,g.a));if(t<0)t+=2*pi;return t>=g.l-2e-12&&t<=g.r+2e-12||t<2e-12&&g.r>=2*pi-2e-12;
}
export function nativeShadow(shape,from,projection=atEye){
 const arcs=silhouetteBoundary(shape,from),d=sub(shape.center,from),extent=shape.radius+Math.hypot(...shape.halfSize.map(x=>x-shape.radius)),dist=len(d);
 return {arcs,projection,axis:dist?unit(d):[0,0,1],alpha:dist>extent?Math.asin(extent/dist):pi,containsLocal:w=>!!hitRoundedBox(shape,from,w,1e-12,Infinity)};
}
export function projectedOpening(poly,n,shadows,boundary,edgeFlux=rational){
 // A zero-area shared material edge can acquire a few ulps of width after
 // repeated projective clipping. Its two parallel edge normals then cannot
 // define a reliable spherical polygon. Bound *all* possible cosine flux
 // before forming those normals. Triangle area / closest range squared
 // bounds solid angle even when true edge orientation is ill-conditioned.
 if(poly.length<3)return {mass:0,error:0,segments:0};
 const anchor=poly[0],centerDir=unit(anchor);
 let near=Math.min(...poly.map(v=>dot(v,centerDir))),twiceArea=0,oriented=[0,0,0];
 for(let j=1;j+1<poly.length;j++){
  const area=cross(sub(poly[j],anchor),sub(poly[j+1],anchor));
  twiceArea+=len(area);oriented=add(oriented,area);
 }
 const winding=Math.sign(dot(oriented,anchor));
 if(near<=0||twiceArea<1e-8*dot(anchor,anchor)){
  // A long segment can cross the anchor's horizon. Projecting onto the
  // direction of its closest point gives a valid lower range for the whole
  // convex cell, including cells created by clipping one native joint twice.
  let a=anchor,e=[0,0,0],longest=0;
  for(let i=0;i<poly.length;i++)for(let j=i+1;j<poly.length;j++){
   const edge=sub(poly[j],poly[i]),length2=dot(edge,edge);
   if(length2>longest){longest=length2;a=poly[i];e=edge;}
  }
  if(longest){const foot=add(a,scale(e,Math.max(0,Math.min(1,-dot(a,e)/longest))));
   if(len(foot))near=Math.max(near,Math.min(...poly.map(v=>dot(v,unit(foot)))));
  }
 }
 if(near>0){
  const upper=twiceArea/(2*pi*near*near);
  if(upper<8e-15)return {mass:0,error:upper,segments:0};
 }
 if(!winding&&!twiceArea)return {mass:0,error:0,segments:0};
 const relevant=[];
 for(const shadow of shadows){
  const u=poly.map(x=>unit(shadow.projection.inv(x))),mid=unit(u.reduce((z,a)=>add(z,a),[0,0,0])),rad=Math.max(...u.map(w=>Math.acos(Math.max(-1,Math.min(1,dot(w,mid))))));
  if(rad<pi/2&&rad+shadow.alpha<pi&&dot(shadow.axis,mid)<Math.cos(rad+shadow.alpha)-8e-15)continue;
  if(!shadow.arcs||u.every(shadow.containsLocal))return {mass:0,error:0,segments:0};
  relevant.push({...shadow,contains:w=>shadow.containsLocal(unit(shadow.projection.inv(w)))});
 }
 if(!relevant.length&&!boundary)return {mass:moments(poly,n,false)[0],error:0,segments:0,clear:true};shadows=relevant;
 const dirs=poly.map(unit),edges=[];
 for(let i=0;i<dirs.length;i++){
  const a=dirs[i],b=dirs[(i+1)%dirs.length],ax=cross(a,b),z=len(ax);if(z<1e-14)continue;const v=scale(ax,1/z),t=Math.atan2(z,dot(a,b));edges.push(winding>=0?greatArc(a,v,t):greatArc(b,scale(v,-1),t));
 }
 if(!edges.length||shadows.some(z=>z.arcs===null))return {mass:0,error:0,segments:0};
 const planes=angularWindow(poly,n),outer={arcs:edges,projection:atEye,contains:w=>planes.every(m=>dot(m,w)>=-1e-14)},domains=[outer,...shadows];
 let sum=0,error=0,segments=0;
 for(const [j,region]of domains.entries())for(const g of region.arcs)for(const P of spans(g,region.projection)){
  const cuts=[-1,1];for(const [k,o]of domains.entries())if(k!==j)for(const g2 of o.arcs)cuts.push(...intersections(P,o.projection,g2));
  cuts.sort((a,b)=>a-b);for(let ix=1;ix<cuts.length;ix++){
   const l=cuts[ix-1],r=cuts[ix];if(r-l<1e-13)continue;const t=(l+r)/2,w=unit(at(P,t));let keep=true;
   for(const [k,o]of domains.entries())if(k!==j){
    const u=unit(o.projection.inv(w)),co=o.arcs.find(h=>corresponding(h,u));
    if(co){
     // For coincident arcs determine which side of the other cone the local
     // left normal enters. Internal boundaries of a union cancel exactly.
     const tangent=add(P[1],scale(P[2],2*t)),inside=cross(w,tangent),V=o.projection.inv(inside),grad=sub(co.v,scale(u,co.c));
     const aligned=dot(grad,V)>0;
     if((k===0||j===0)?aligned||j!==0:!aligned||k<j){keep=false;break;}
    }else if(k===0?!o.contains(w):o.contains(w)){keep=false;break;}
   }
   if(!keep)continue;
   if(boundary)boundary(P,l,r,j===0?1:-1);
   const q=edgeFlux(P,l,r,n);sum+=(j===0?1:-1)*q[0];error+=q[1];segments+=q[2];
  }
 }return {mass:sum/(2*pi),error:error/(2*pi),segments,clear:!shadows.length};
}

// Reuse the same oriented contour and intersections for nested source levels.
export {at as curvePoint,spans as curveSpans,intersections as curveIntersections,rational as curveFlux};
export {roots as polynomialRoots};
