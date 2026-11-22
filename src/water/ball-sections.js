// Cartesian moments of a ball slice whose two transverse coordinates
// cover complete disk quadrants. Integrate the slice itself, so a thin
// interval never subtracts two nearly equal solid-angle primitives.
const rules=new Map();
export function gauss(order) {
  if(rules.has(order)) return rules.get(order);
  const rule=[];
  for(let i=0;i<Math.ceil(order/2);i++) {
    let x=Math.cos(Math.PI*(i+.75)/(order+.5)),derivative;
    for(let k=0;k<10;k++) {
      let p=1,q=0;
      for(let j=1;j<=order;j++) { const old=p; p=((2*j-1)*x*p-(j-1)*q)/j; q=old; }
      derivative=order*(q-x*p)/((1-x)*(1+x));
      const next=x-p/derivative;
      if(next===x) break;
      x=next;
    }
    const w=1/((1-x)*(1+x)*derivative**2);
    rule.push([(1-x)/2,w]);
    if(2*i+1<order) rule.push([(1+x)/2,w]);
  }
  rules.set(order,rule); return rule;
}

function quadrant(p,q) {
  if(p>=2) return (p-1)/(p+q)*quadrant(p-2,q);
  if(q>=2) return (q-1)/(p+q)*quadrant(p,q-2);
  if(p && q) return .5;
  return p || q ? 1 : Math.PI/2;
}

function slice(a,b,k,p,q) {
  const twice=p+q+2, m=Math.floor(twice/2), width=b-a;
  if(!(width>0)) return 0;
  let value=0;
  if(twice%2===0) {
    // The integrand is polynomial of degree k+2m.
    for(const [z,w] of gauss(Math.ceil((k+2*m+1)/2))) {
      const t=a+width*z,tail=1-b+width*(1-z);
      value+=w*t**k*(tail*(1+t))**m;
    }
    value*=width;
  } else {
    // t=1-x² removes the square-root endpoint. The only nonpolynomial
    // factor left is sqrt(1+t), with t between a and b. Its binomial
    // expansion about the interval midpoint has ratio at most 1/3.
    const root=Math.sqrt(1-a),end=Math.sqrt(1-b),dx=width/(root+end);
    const ratio=width/(2+a+b);
    const terms=ratio ? Math.ceil(Math.log(Number.EPSILON/8)/Math.log(ratio)) : 0;
    const degree=twice+1+2*k+2*m+2*terms;
    for(const [z,w] of gauss(Math.ceil((degree+1)/2))) {
      const x=end+dx*z,t=a+dx*(1-z)*(root+x);
      value+=w*2*x**(twice+1)*t**k*(1+t)**m*Math.sqrt(1+t);
    }
    value*=dx;
  }
  return value*quadrant(p,q)/twice;
}

function transverse(a,b,r) {
  if(a<=-r && b>=r) return [1,-1];
  if(a===0 && b>=r) return [1];
  if(a<=-r && b===0) return [-1];
  return null;
}

export function slabBallMoments(lo,hi) {
  for(let i=0;i<3;i++) {
    const j=(i+1)%3,k=(i+2)%3,a=Math.max(-1,lo[i]),b=Math.min(1,hi[i]);
    if(b<=a) return ()=>0;
    const d=Math.max(a,-b,0),r=Math.sqrt((1-d)*(1+d));
    const sy=transverse(lo[j],hi[j],r),sz=transverse(lo[k],hi[k],r);
    if(!sy || !sz) continue;
    const cache=new Map();
    return powers=>{
      const key=powers.join(',');
      if(cache.has(key)) return cache.get(key);
      const [n,p,q]=[powers[i],powers[j],powers[k]];
      const sign=sy.reduce((s,v)=>s+v**p,0)*sz.reduce((s,v)=>s+v**q,0);
      let integral=0;
      if(sign && b>0) integral+=slice(Math.max(0,a),b,n,p,q);
      if(sign && a<0) integral+=(-1)**n*slice(Math.max(0,-b),-a,n,p,q);
      const value=sign*integral;
      cache.set(key,value); return value;
    };
  }
  return null;
}
