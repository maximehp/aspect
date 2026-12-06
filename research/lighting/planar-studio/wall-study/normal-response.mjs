// Positive angular cosine measures on a cylinder. In the constant-incident
// limit I(theta) is a positive superposition of clamped directional cosines.
export function normalDesign(c,u,v,angles,degree){
 const [,,lo,hi]=c.localBounds??[-1,1,-1,1],theta=Math.PI*(1+(lo+hi+v*(hi-lo))/2)/4;
 const t=(u+1)/2,bernstein=degree===2?[(1-t)**2,2*t*(1-t),t*t]:[(1-t)**3,3*t*(1-t)**2,3*t*t*(1-t),t**3];
 return bernstein.flatMap(b=>[b,...angles.map(phi=>b*Math.max(0,Math.cos(theta-phi)))]);
}
function polynomial(p,u,v,a){
 const T=t=>{const z=[1,t];for(let j=2;j<=p;j++)z.push(2*t*z[j-1]-z[j-2]);return z.slice(0,p+1);};
 const rgb=[0,0,0];let j=0;
 for(const x of T(u))for(const y of T(v))for(let k=0;k<3;k++)rgb[k]+=x*y*a[j++];
 return rgb;
}
export function bindNormalResponses(P){
 if(!P.normalResponses?.length)return null;
 const map=new Map(P.normalResponses.map(a=>[a.id,a]));
 return (c,u,v)=>{
  const a=map.get(c.normalResponseId);if(!a)return null;
  // A mathematically restricted chart uses its parent's physical coordinates.
  const [L,R,B,T]=a.bounds,[l,r,b,t]=c.localBounds??[-1,1,-1,1];
  const s=(l+r+(r-l)*u-L-R)/(R-L),q=(b+t+(t-b)*v-B-T)/(T-B);
  const design=normalDesign({localBounds:a.bounds},s,q,a.angles,a.degree);
  const old=polynomial(a.originalDegree,s,q,a.old),out=old.map(x=>-x);
  let j=0;for(const z of design)for(let k=0;k<3;k++)out[k]+=z*a.coeff[j++];
  return out;
 };
}
