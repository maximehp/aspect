import {jointPortalWeights} from './joint-portal-flux.mjs';
// The solid angle of a projected opaque polygon under the donor's physical
// point-lamp distribution. A uniform direction on the donor-facing hemisphere
// lands on its plane with density h/(2*pi*(h*h+r*r)^(3/2)).
import {dot,cross,sub,unit} from '../../../../src/cpu-geometry.js';
import {corners,clip,moments} from './screened-donor.mjs';
const scale=(a,x)=>a.map(v=>v*x),twopi=2*Math.PI;
import {coneArea} from './spherical-triangle-area.mjs';
export {coneArea} from './spherical-triangle-area.mjs';
import {roundedDrive} from './rounded-donor-drive.mjs';
import {portalWeights} from './portal-shadow-modes.mjs';
function blocked(f,L,p,n,screen){
 const gap=dot(sub(f.center,p),f.normal),lh=dot(sub(f.center,L),f.normal);
 if(gap*lh<=0||Math.abs(gap)<1e-12||screen.length<3)return 0;
 const b=screen.map(v=>sub(v,p)),axis=scale(f.normal,Math.sign(gap)),a=clip(clip(b,axis),scale(axis,-1),-Math.abs(gap));
 if(a.length<3)return 0;
 // Multiply every projected corner by its positive depth. The construction
 // remains finite when a corner lies at infinity on the source plane.
 const pl=sub(p,L);return coneArea(a.map(d=>{const t=dot(d,axis)/Math.abs(gap);return d.map((v,k)=>v+t*pl[k]);}))/twopi;
}
export function opticalGeometry(f,n,b,source,L){
 const vertices=clip(corners(b),n,dot(n,f.center));
 if(vertices.length<3)return null;
 const fU=Math.hypot(...b.axisU),fV=Math.hypot(...b.axisV),depth=Math.sqrt(fU*fV)*.5;
 const height=dot(sub(L,source.center),source.normal),wide=L.map((v,k)=>v+source.normal[k]*height);
 return {vertices,depth,n,source:{center:source.center,normal:source.normal},L,wide};
}
export function shadowWeights(s,p){
 const {vertices,n,source,L,wide,depth}=s,rel=vertices.map(z=>sub(z,p)),ret=p.map((v,k)=>v-depth*n[k]);
 const a=moments(rel,n,false)[0],b=moments(vertices.map(z=>sub(z,ret)),n,false)[0],q=blocked(source,L,p,n,vertices);
 const w=blocked(source,wide,p,n,vertices),v=blocked(source,L,ret,n,vertices);
 return [a,a-b,q,q-w,q-v];
}

export function shadowCorrection(side,x,y){
 const p=side.center.map((v,k)=>v+x*side.axisU[k]+y*side.axisV[k]),J=[0,0,0];
 for(const s of side.modes){
  const w=s.geometry.kind==='joint-portal'?jointPortalWeights(s.geometry,p):s.geometry.kind==='rounded-drive'?roundedDrive(s.geometry,p):s.geometry.kind==='portal'?portalWeights(s.geometry,p):shadowWeights(s.geometry,p),uv=[1,x,y,x*y];
  for(const t of s.terms){const v=w[t.feature]*uv[t.spatial];for(let k=0;k<3;k++)J[k]+=v*t.coeff[k];}
 }
 return J;
}
