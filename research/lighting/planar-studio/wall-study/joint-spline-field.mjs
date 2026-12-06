import {materialCoordinate} from './material-coordinate.mjs';
// Every fitted wedge lives on its original unbroken surface. Summing the
// jointly constrained corrections preserves the compact piecewise quadratics
// and makes their finite donor projection additive at every receiver.
import {smoothBox} from './compact-quadratic.mjs';
export function bindJointSplines(P){
 if(!P.jointSplines?.length)return null;const sides=new Map();
 for(const g of P.jointSplines){const key=2*g.owner+Number(g.sign<0);if(!sides.has(key))sides.set(key,[]);sides.get(key).push(g);}
 return (c,u,v,old)=>{
  if(!old)return 1;if(c.axes||c.dead)return old;const groups=sides.get(2*c.owner+Number(c.sign<0));if(!groups)return old;
  const J=old.slice();
  for(const s of groups){const [x,y]=materialCoordinate(c,u,v,s.physicalUV),[A,B]=s.map,X=A[0]+A[1]*x+A[2]*y,Y=B[0]+B[1]*x+B[2]*y;if(X<=0||X>=1||Y<0||Y>=1)continue;
   for(const [j,[cx,cy,sx,sy]]of s.atoms.entries()){
    const dx=(X-cx)/sx,dy=(Y-cy)/sy;if(Math.max(Math.abs(dx),Math.abs(dy))>=2)continue;
    const a=s.gain*smoothBox(dx,dy);for(let k=0;k<3;k++)J[k]+=a*s.coeff[j][k];
   }
  }return J;
 };
}
