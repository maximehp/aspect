import {dot,cross,unit} from '../../../../src/cpu-geometry.js';
const twopi=2*Math.PI;
export function triangleArea(a,b,c){
 return 2*Math.atan2(dot(a,cross(b,c)),1+dot(a,b)+dot(b,c)+dot(c,a));
}
export function coneArea(P){
 if(P.length<3)return 0;
 const u=P.map(unit);let s=0;for(let i=1;i+1<u.length;i++)s+=triangleArea(u[0],u[i],u[i+1]);return Math.min(twopi,Math.abs(s));
}
