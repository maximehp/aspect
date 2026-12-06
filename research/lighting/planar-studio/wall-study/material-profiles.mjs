import {shadowCorrection} from './poisson-shadow.mjs';
import {materialCoordinate} from './material-coordinate.mjs';
// Compact C2 radiance modes on a smooth material. Spatial bins only locate
// continuous functions and never contain samples of the illumination field.
import {sheetAperture} from './sheet-aperture.mjs';
import {parallelNearMass} from './parallel-near-measure.mjs';
export function bindMaterialProfiles(packet){
 if(!packet.materialProfiles?.length)return null;
 const cell=x=>Math.max(0,Math.min(23,Math.floor(12*(x+1)))),sides=new Map();
 for(const s of packet.materialProfiles){
  const bins=Array.from({length:576},()=>[]);
  for(const p of s.profiles)for(let i=cell(p.x-p.sx);i<=cell(p.x+p.sx);i++)for(let j=cell(p.y-p.sy);j<=cell(p.y+p.sy);j++)bins[24*i+j].push(p);
  sides.set(2*s.owner+Number(s.sign<0),{bins,reliability:s.reliability,exchange:s.exchange,physical:s.physicalUV,returns:s.returnModes,shadow:s.shadowModel});
 }
 return(c,u,v,prior)=>{
  if(c.axes||c.dead)return prior;
  const side=sides.get(2*c.owner+Number(c.sign<0));if(!side)return prior;
  const {bins,reliability}=side;
  const [x,y]=materialCoordinate(c,u,v,side.physical),J=prior.slice();
  const near=bins[24*cell(x)+cell(y)];if(!near.length&&!side.returns?.length&&!side.shadow)return prior;
  if(side.shadow){const coords=side.physical?[x,y]:materialCoordinate(c,u,v,true),q=shadowCorrection(side.shadow,...coords);for(let k=0;k<3;k++)J[k]+=q[k];}
  if(side.returns?.length){
   const [a,b]=materialCoordinate(c,u,v,true);
   for(const mode of side.returns){
    const e=mode.exchange,mass=parallelNearMass(e,a,b);if(!mass)continue;
    const xy=mode.center.map((o,k)=>2*Math.atan((e.xAxis[k]*a+e.yAxis[k]*b-o)/mode.span[k])/Math.PI);
    const [U,V]=xy.map(x=>{const basis=[1,x];for(let d=2;d<=mode.degree;d++)basis.push(2*x*basis[d-1]-basis[d-2]);return basis;});
    let z=0;for(let i=0;i<=mode.degree;i++)for(let j=0;j<=mode.degree-i;j++){const w=mass*U[i]*V[j];for(let k=0;k<3;k++)J[k]+=w*mode.coeff[z][k];z++;}
   }
  }
  if(!near.length)return J;
  let gain=1;
  if(reliability){let w=.001,s=0;for(const [j,[a,b]]of reliability.centers.entries()){
    const r=Math.hypot(x-a,y-b)/reliability.radius;if(r>=1)continue;
    const v=(1-r)**4*(1+4*r);w+=v;s+=v*reliability.gains[j];
   }gain=s/w;
  }
  if(side.exchange){
   const m=side.exchange;
   if(m.fullAperture){const [a,b]=materialCoordinate(c,u,v,true);gain*=1-sheetAperture(m,a,b);}
   else gain*=1-parallelNearMass(m,x,y);
  }
  for(const p of near){
   const a=(x-p.x)/p.sx,b=(y-p.y)/p.sy;if(Math.abs(a)>=1||Math.abs(b)>=1)continue;
   const w=((1-a*a)*(1-b*b))**3,s=p.axis?b:a,mu=[1,3*s,8*s*s-1,8*s*s*s-s];
   for(let k=0;k<3;k++)for(let j=0;j<4;j++)J[k]+=gain*w*mu[j]*p.coeff[j][k];
  }return J;
 };
}
