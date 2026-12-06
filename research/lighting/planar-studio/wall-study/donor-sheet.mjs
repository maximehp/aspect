// Whole-sheet functions of finite donor footprints. All polygons are clipped to
// the fixed receiving half-space during preparation. Vertices use the receiver's
// local orthonormal frame. A query only evaluates a finite spherical boundary sum.
export function footprintMass(poly,x,y) {
  let sum=0;
  for(let i=0;i<poly.length;i++){
    const a=poly[i],b=poly[(i+1)%poly.length],ax=a[0]-x,ay=a[1]-y,bx=b[0]-x,by=b[1]-y;
    const cx=ay*b[2]-a[2]*by,cy=a[2]*bx-ax*b[2],cz=ax*by-ay*bx,len=Math.hypot(cx,cy,cz);
    if(len>0)sum+=cz*Math.atan2(len,ax*bx+ay*by+a[2]*b[2])/len;
  }
  return Math.abs(sum)/(2*Math.PI);
}
export function materialMasses(group,u,v){
  const [a,b,c]=group.coords,x=a*u+b*v,y=c*v;
  return group.donors.map(q=>q.polys.reduce((s,p)=>s+footprintMass(p,x,y),0));
}
export function sheetGate(x,y,width){
  function gate(a){const t=Math.max(0,Math.min(1,(1-a*a)/width));return t*t*t*(10+t*(-15+6*t));}
  return gate(x)*gate(y);
}
function cheb(x,n){const a=[1,x];while(a.length<=n)a.push(2*x*a.at(-1)-a.at(-2));return a;}
export function donorFeatures(x,y,m,degree){
  const a=cheb(x,degree),b=cheb(y,degree),v=[];
  for(let n=0;n<=degree;n++)for(let k=0;k<=n;k++)v.push(a[k]*b[n-k]);
  for(const s of m)v.push(s,s*x,s*y,s*x*y);
  return v;
}
export function bindDonorSheets(P){
  if(!P.donorSheets?.length)return null;
  const by=new Map(P.donorSheets.map(s=>[2*s.owner+Number(s.sign<0),s]));
  return (c,u,v,old)=>{
    const s=by.get(2*c.owner+Number(c.sign<0));if(!s||c.axes)return old??1;
    const [l,r,b,t]=c.bounds,x=(l+r+u*(r-l))/2,y=(b+t+v*(t-b))/2,gate=sheetGate(x,y,s.width);
    if(!gate)return old??1;
    const transmission=1-gate*s.gain;if(!old)return transmission;
    const feat=donorFeatures(x,y,materialMasses(s,x,y),s.degree),rgb=old.map(a=>transmission*a);
    for(let j=0;j<feat.length;j++)for(let k=0;k<3;k++)rgb[k]+=gate*feat[j]*s.coeff[j][k];
    return rgb;
  };
}
