import {materialExpansion} from './material-expansion.mjs';
// Riesz representer of a measured spatial difference in a compact C2 kernel.
// Its untruncated normal integral and first moment vanish because the testing
// weights annihilate constant and affine radiance.
export const locations=[-1,-.3,.3,1],weights=[.3,-1,1,-.3];
const kernel=x=>{x=Math.abs(x);return x>=1?0:(1-x)**4*(1+4*x);};
const normal=t=>weights.reduce((v,w,i)=>v+w*kernel((t-locations[i])/.95),0);
const normalization=weights.reduce((v,w,i)=>v+w*normal(locations[i]),0);
export function waveAt(a,x,y){
 const s=(a.axis?y:x)-a.cut,t=(a.axis?x:y)-a.mid;
 if(Math.abs(s)>1.95*a.width||Math.abs(t)>=a.span)return null;
 const z=t/a.span,q=normal(s/a.width)/normalization*(1-z*z)**3;
 return [q,q*z];
}
export function waveMap(atoms){
 const grid=Array.from({length:256},()=>[]),bin=x=>Math.max(0,Math.min(15,Math.floor(8*(x+1))));
 for(const [j,e]of atoms.entries()){
  const perp=[e.cut-1.95*e.width,e.cut+1.95*e.width],along=[e.mid-e.span,e.mid+e.span],u=e.axis?along:perp,v=e.axis?perp:along;
  for(let i=bin(u[0]);i<=bin(u[1]);i++)for(let k=bin(v[0]);k<=bin(v[1]);k++)grid[i*16+k].push([j,e]);
 }
 return (x,y)=>{const v=[];for(const [j,e] of grid[16*bin(x)+bin(y)]){const q=waveAt(e,x,y);if(q&&q[0]!==0)v.push([2*j,...q]);}return v;};
}
export function bindContrastWave(P){
 if(!P.contrastWaves?.length)return null;
 const groups=new Map(P.contrastWaves.map(q=>[2*q.owner+Number(q.sign<0),q.kind==='material'?{material:materialExpansion(q,waveMap)}:{at:waveMap(q.atoms),coeff:q.coeff}]));
 return (c,u,v)=>{
  if(c.axes)return null;const g=groups.get(2*c.owner+Number(c.sign<0));if(!g)return null;
  const [l,r,b,t]=c.bounds,x=(l+r+(r-l)*u)/2,y=(b+t+(t-b)*v)/2,out=[0,0,0];
  if(g.material)return g.material(x,y);
  for(const [i,a,b]of g.at(x,y))for(let k=0;k<3;k++)out[k]+=a*g.coeff[i][k]+b*g.coeff[i+1][k];return out;
 };
}
