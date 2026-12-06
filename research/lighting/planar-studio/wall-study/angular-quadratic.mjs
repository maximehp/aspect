// Integrate (n.s) s_i s_j over a geodesic polygon. On the unit sphere
// Delta[(n.s)s_i s_j] = 2(n_i s_j+n_j s_i+delta_ij n.s)-12(n.s)s_i s_j.
// The divergence theorem leaves a finite boundary term and vector area.
import {dot,cross} from '../../../../src/cpu-geometry.js';
export const components=[[0,0],[1,1],[2,2],[0,1],[0,2],[1,2]];
export function quadraticArc(n){
 const vector=[0,0,0],boundary=new Float64Array(6);
 return {edge(u,k,theta){
  const t=cross(k,u),sn=Math.sin(theta),cs=Math.cos(theta),a=(theta+sn*cs)/2,c=(theta-sn*cs)/2,b=sn*sn/2;
  const C=(i,j)=>a*u[i]*u[j]+b*(u[i]*t[j]+t[i]*u[j])+c*t[i]*t[j];
  const row=[0,1,2].map(i=>[0,1,2].reduce((v,j)=>v+n[j]*C(i,j),0));
  for(let i=0;i<3;i++)vector[i]+=.5*theta*k[i];
  const z=dot(n,k);for(const [h,[i,j]]of components.entries())boundary[h]+=z*C(i,j)+k[i]*row[j]+k[j]*row[i];
 },finish(){const z=dot(n,vector);
  return components.map(([i,j],h)=>(2*(n[i]*vector[j]+n[j]*vector[i]+(i===j?z:0))+boundary[h])/(12*Math.PI));
 }};
}
export function hemiSecond(n){return components.map(([i,j])=>((i===j?1:0)+n[i]*n[j])/4);}
export function quadraticLobes(m){
 const index=[[4,7,8],[7,5,9],[8,9,6]];
 const out=[];
 for(let a=0;a<6;a++)for(let b=a;b<6;b++){
  const i=a>>1,j=b>>1,pa=a%2?-1:1,pb=b%2?-1:1;
  out.push((1+(a!==b))*(m[0]+pa*m[1+i]+pb*m[1+j]+pa*pb*m[index[i][j]])/36);
 }return out;
}
