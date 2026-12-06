// Exact cosine masses of the nine regions cut out by the four extended rim planes.
// A bilinear finite difference of the marginal distribution gives each mass.
export function portMasses(pair,x,y){
 const [a,b]=pair.rows,u=a[0]+a[1]*x+a[2]*y,v=b[0]+b[1]*x+b[2]*y;
 const X=[u-a[3],u+a[3]],Y=[v-b[3],v+b[3]],A=X.map(x=>x/Math.hypot(1,x)),B=Y.map(y=>y/Math.hypot(1,y));
 const C=[[0,0,0,0],[0,0,0,(1+A[0])/2],[0,0,0,(1+A[1])/2],[0,(1+B[0])/2,(1+B[1])/2,1]];
 for(let i=0;i<2;i++)for(let j=0;j<2;j++)C[i+1][j+1]=(1+A[i]+B[j])/4+
   (A[i]*Math.atan(Y[j]/Math.hypot(1,X[i]))+B[j]*Math.atan(X[i]/Math.hypot(1,Y[j])))/(2*Math.PI);
 const m=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)m.push(C[i+1][j+1]-C[i][j+1]-C[i+1][j]+C[i][j]);return m;
}
export const lowModes=(u,v)=>[1,u,v,u*v,2*u*u-1,2*v*v-1];
export function bindPorts(P){
 if(!P.portFields?.patches.length)return null;
 const {pairs,patches}=P.portFields,by=new Map(patches.map(p=>[p.id,p]));
 return (c,u,v,parts)=>{
  if(c.overlapId==null)return null;
  const [l,r,b,t]=c.bounds,x=(l+r+(r-l)*u)/2,y=(b+t+(t-b)*v)/2,vec=[0,0,0],cache=new Map();
  function add(g,w){
   const p=by.get(g.overlapId);if(!p)return;
   const [l,r,b,t]=P.overlapPatches[g.overlapId].bounds;
   let m=cache.get(p.pair);if(!m){m=portMasses(pairs[p.pair],x,y);cache.set(p.pair,m);}
   const phi=[...lowModes((2*x-l-r)/(r-l),(2*y-b-t)/(t-b)),...m];
   for(let j=0;j<phi.length;j++)for(let k=0;k<3;k++)vec[k]+=w*phi[j]*p.coeff[3*j+k];
  }
  if(parts)for(const [g,,,w]of parts)add(g,w);else add(c,1);
  return vec;
 };
}
