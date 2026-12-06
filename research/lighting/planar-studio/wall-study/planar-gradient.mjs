// Finite Lambertian return from affine radiance in donor MATERIAL position.
// Vertices are relative to the receiver. The receiver horizon and any planar
// occlusion must be clipped first. The remaining polygon is planar and convex.
import {dot,cross,unit,sub} from '../../../../src/cpu-geometry.js';
import {moments} from './screened-donor.mjs';
// Coefficients B_(2j)/(2j+1)! of Li2(1-exp(-u)), through degree 29.
const bernoulli=[0.027777777777777776, -0.0002777777777777778, 4.72411186696901e-06, -9.185773074661964e-08, 1.8978869988971e-09, -4.0647616451442256e-11, 8.921691020456452e-13, -1.9939295860721074e-14, 4.518980029619918e-16, -1.0356517612181247e-17, 2.395218621026187e-19, -5.581785874325009e-21, 1.3091507554183213e-22, -3.0874198024267403e-24];
export function dilogImag(x,y){
 if(y===0)return 0;
 if(x>.5){
  const lr=Math.log(Math.hypot(x,y)),li=Math.atan2(y,x),rr=Math.log(Math.hypot(1-x,y)),ri=Math.atan2(-y,1-x);
  return -(lr*ri+li*rr)-dilogImag(1-x,-y);
 }
 const a=-Math.log(Math.hypot(1-x,y)),b=Math.atan2(y,1-x),r=a*a-b*b,i=2*a*b;
 let zr=bernoulli.at(-1),zi=0;
 for(let j=bernoulli.length-2;j>=0;j--){const real=bernoulli[j]+zr*r-zi*i;zi=zr*i+zi*r;zr=real;}
 const cr=a*r-b*i,ci=a*i+b*r;
 return b-.25*i+cr*zi+ci*zr;
}
function logAreaEdge(s,u,v,h){
 if(!s||v===u)return 0;
 const w=Math.abs(s),a=Math.asinh(w/h),ratio=Math.exp(-2*a);
 function primitive(t){
  const len=Math.hypot(t,w),si=t/len,co=w/len,x=si*si-co*co,y=-2*si*co;
  return -.5*(dilogImag(ratio*x,ratio*y)-dilogImag(x,y));
 }
 return Math.sign(s)*(a*Math.atan2(w*(v-u),w*w+u*v)+primitive(v)-primitive(u));
}
export function affinePolygon(poly,n,m,U){
 if(poly.length<3)return {mass:0,first:[0,0,0]};
 const h=dot(poly[0],m),ah=Math.abs(h),mass=moments(poly,n,false)[0];
 if(!ah||!mass)return {mass:0,first:[0,0,0]};
 const V=cross(m,U),nu=dot(n,U),nv=dot(n,V),nh=dot(n,m)*h;
 const xy=poly.map(q=>[dot(q,U),dot(q,V)]);let area=0,logArea=0,bx=0,by=0;
 for(const [j,[x,y]]of xy.entries()){
  const [xx,yy]=xy[(j+1)%xy.length],dx=xx-x,dy=yy-y,L=Math.hypot(dx,dy);if(!L)continue;
  const ex=dx/L,ey=dy/L,ax=ey,ay=-ex,s=ax*x+ay*y,t=ex*x+ey*y,tt=t+L,lambda=Math.hypot(h,s);
  const I=Math.atan2(lambda*L,lambda*lambda+t*tt)/lambda;
  const J=.5*Math.log1p(L*(tt+t)/(lambda*lambda+t*t));
  const term=(nh+s*(ax*nu+ay*nv))*I+(ex*nu+ey*nv)*J;
  bx+=ax*term;by+=ay*term;area+=s*L;logArea+=logAreaEdge(s,t,tt,ah);
 }
 const a=Math.sign(area)*ah/(2*Math.PI),mx=a*(nu*logArea-bx),my=a*(nv*logArea-by);
 return {mass,first:m.map((z,k)=>mass*h*z+mx*U[k]+my*V[k])};
}
// First moment about the donor's material origin in its original (possibly
// skew) UV coordinates. The returned tuple dots directly with [L0,Lu,Lv].
export function materialGradient(parts,f,p,n){
 const U=unit(f.axisU),offset=sub(p,f.center),sum=[0,0,0];
 for(const poly of parts){
  const {mass,first}=affinePolygon(poly,n,f.normal,U),delta=first.map((v,k)=>v+mass*offset[k]);
  sum[0]+=mass;sum[1]+=dot(delta,f.dualU);sum[2]+=dot(delta,f.dualV);
 }return sum;
}

// Six material moments in the donor tangent frame, with the origin at the
// orthogonal projection of the receiver. The boundary primitive for log area
// is shared by all linear and quadratic coefficients.
export function quadraticPolygon(poly,n,m,U){
 const result=[0,0,0,0,0,0];
 if(poly.length<3)return result;
 const V=cross(m,U),h=dot(poly[0],m),ah=Math.abs(h);if(!ah)return result;
 const xy=poly.map(p=>[dot(p,U),dot(p,V)]),eta=h*dot(n,m),nt=[dot(n,U),dot(n,V)];
 const orientation=Math.sign(xy.reduce((area,[x,y],i)=>{const [a,b]=xy[(i+1)%xy.length];return area+x*b-y*a;},0));if(!orientation)return result;
 let J=0;const J1=[0,0],boundary=[0,0],B=[[0,0],[0,0]];
 for(const [k,[x,y]] of xy.entries()){
  const [a,b]=xy[(k+1)%xy.length],L=Math.hypot(a-x,b-y);if(!L)continue;
  const e=[(a-x)/L,(b-y)/L],nu=[orientation*e[1],-orientation*e[0]],s=nu[0]*x+nu[1]*y,t=e[0]*x+e[1]*y,end=t+L;
  const D=Math.hypot(h,s),angle=Math.atan2(L*D,D*D+t*end),R=angle/D,S=.5*Math.log1p(L*(end+t)/(D*D+t*t));
  const ne=nt[0]*e[0]+nt[1]*e[1],A=eta+s*(nt[0]*nu[0]+nt[1]*nu[1]),weight=A*R+ne*S;
  J+=logAreaEdge(s,t,end,ah);
  const logLine=L*Math.log(D*D+t*t)+2*end*S-2*L+2*D*angle;
  for(let i=0;i<2;i++){
   J1[i]+=.5*nu[i]*logLine;boundary[i]+=nu[i]*weight;
   for(let j=0;j<2;j++)B[i][j]+=nu[i]*(s*nu[j]*weight+e[j]*(A*S+ne*(L-D*angle)));
  }
 }
 const scale=ah/(2*Math.PI),trace=eta*J+nt[0]*J1[0]+nt[1]*J1[1];
 result[0]=moments(poly,n,false)[0];
 for(let i=0;i<2;i++)result[1+i]=scale*(nt[i]*J-boundary[i]);
 result[3]=scale*(trace+nt[0]*J1[0]-B[0][0]);result[5]=scale*(trace+nt[1]*J1[1]-B[1][1]);
 result[4]=.5*scale*(nt[0]*J1[1]+nt[1]*J1[0]-B[0][1]-B[1][0]);return result;
}
export function quadraticEmission(parts,f,p,n,emission){
 const U=unit(f.axisU),V=cross(f.normal,U),v=sub(p,f.center),a=dot(v,U),b=dot(v,V),mu=[0,0,0,0,0,0],rgb=[0,0,0];
 for(const poly of parts){const q=quadraticPolygon(poly,n,f.normal,U);for(let k=0;k<6;k++)mu[k]+=q[k];}
 const [mass,x,y,xx,xy,yy]=mu;
 const sx=x+a*mass,sy=y+b*mass,sxx=xx+2*a*x+a*a*mass,sxy=xy+a*y+b*x+a*b*mass,syy=yy+2*b*y+b*b*mass;
 for(const term of emission){
  const ids=term.powers.flatMap((t,k)=>Array(t).fill(k));let sum=mass;
  if(ids.length===1){const [i]=ids;sum=U[i]*sx+V[i]*sy;}
  else if(ids.length===2){const [i,j]=ids;sum=U[i]*U[j]*sxx+(U[i]*V[j]+U[j]*V[i])*sxy+V[i]*V[j]*syy;}
  else if(ids.length>2)throw Error('Quadratic material moments require total degree at most two');
  for(let k=0;k<3;k++)rgb[k]+=sum*term.rgb[k];
 }return rgb;
}
