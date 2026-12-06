// Cosine-weighted measure on a sphere seen from an exterior sheet point.
// The latitude cutoff is the true silhouette. The longitude substitution
// resolves the sharp angular denominator near grazing contact.
const rules=new Map();
export function gauss(n){
  if(rules.has(n))return rules.get(n);
  const nodes=[];
  for(let j=0;j<n;j++){
    let x=Math.cos(Math.PI*(j+.75)/(n+.5)),d;
    for(let k=0;k<8;k++){
      let p=1,q=x;
      for(let i=2;i<=n;i++)[p,q]=[q,((2*i-1)*x*q-(i-1)*p)/i];
      d=n*(p-x*q)/(1-x*x);x-=q/d;
    }
    nodes.push([(1+x)/2,1/((1-x*x)*d*d)]);
  }rules.set(n,nodes);return nodes;
}
export function sphereMeasure(b,s,sign,nLat,nAz,visit){
  const ring=Math.sqrt((1-b)*(1+b)),a=ring+s,excess=s*(2*ring+s);
  const delta=(sign*a*Math.sqrt(excess)-b*excess)/(1+excess),range=Math.asinh(Math.abs(delta)/s);
  for(const [u,wu] of gauss(nLat)){
    const y=range*(1-Math.cos(Math.PI*u))/2,mu=b+sign*s*Math.sinh(y),q=Math.sqrt(Math.max(0,(1-mu)*(1+mu)));
    const dmu=s*Math.cosh(y)*range*.5*Math.PI*Math.sin(Math.PI*u);
    const low=(a-q)**2+(b-mu)**2,high=(a+q)**2+(b-mu)**2;
    const sinHalf=Math.sqrt(Math.max(0,(excess-low)/(4*a*q)));
    if(!sinHalf)continue;
    const gamma=2*Math.asin(Math.min(1,sinHalf)),k=Math.sqrt(low/high);
    const limit=Math.atan2(Math.sin(gamma/2),k*Math.cos(gamma/2));
    for(const [v,wv]of gauss(nAz)){
      const eta=limit*v,sn=Math.sin(eta),cs=Math.cos(eta),z=k*sn,t=2*Math.atan2(z,cs);
      const arc=2*k*limit/(cs*cs+z*z),den=low+4*a*q*Math.sin(t/2)**2;
      const weight=dmu*wu*wv*arc*Math.abs(mu-b)*Math.max(0,excess-den)/(2*Math.PI*den*den);
      visit(mu,q,-t,weight);visit(mu,q,t,weight);
    }
  }
}
