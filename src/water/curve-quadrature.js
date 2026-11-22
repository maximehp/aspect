// Bound chord integration in a prism whose displacement is predominantly
// quadratic along one section axis. Both velocity and its affine test
// fields remain three-dimensional. All discarded geometry enters the bound.
import { cross, dot, length, normalise, plus, scale, sub } from './geometry.js';
import { gauss } from './ball-sections.js';
import { cubicAt } from './curve-fibers.js';

const zero=()=>[0,0,0];
const square=()=>Array.from({length:6},()=>new Float64Array(6));
const precision=2e-13;

// A trig polynomial of degree n, summed at m±v, is a polynomial of
// degree 2n in sin(v/2)/s. Expand the sole remaining square root in the
// Jacobian. Its positive binomial tail is at most k^terms/(1-k).
function arcRule(a,b,n) {
  const m=(a+b)/2,s=Math.sin((b-a)/4),k=s*s;
  const terms=k ? Math.ceil(Math.log(precision*(1-k))/Math.log(k)) : 0;
  const rule=[];
  for(const [t,w] of gauss(n+terms+1)) {
    const v=2*Math.asin(s*t),weight=2*s*w/Math.sqrt(1-k*t*t);
    rule.push([m-v,weight],[m+v,weight]);
  }
  return rule;
}

// In q=tan(elevation/2) the complete smooth integrand, including a
// linear interpolation weight, has denominator (1+q²)^13 or lower.
// Multiply to that common denominator. A truncated reciprocal expansion
// integrates exactly, with relative tail bounded for any positive Gram.
function depthRule(lo,hi) {
  const gap=(hi*hi-lo*lo)/(1+hi*hi);
  let coefficient=1,terms=0;
  do {
    terms++;
    coefficient*=gap*(12+terms)/terms;
  } while(coefficient/(1-gap*(13+terms)/(1+terms))>precision || gap*(13+terms)/(1+terms)>=1);
  return gauss(15+terms);
}

const monomials=[[0,0,0],[1,0,0],[0,1,0],[2,0,0],[1,1,0],[0,2,0],
  [0,0,1],[1,0,1],[0,1,1],[0,0,2],[1,0,2],[0,1,2]];
const key=(i,j,k)=>i+5*j+25*k;
const products=monomials.map(a=>monomials.map(b=>key(...a.map((v,i)=>v+b[i]))));
const powers=[...new Set(products.flat())].map(k=>[k,k%5,Math.floor(k/5)%5,Math.floor(k/25)]).filter(a=>a[2]%2===0);
const emptyMoments=()=>new Float64Array(125);
function cuts(xs,a,b) {
  return [...new Set([a,...xs.filter(x=>x>a && x<b),b])].sort((x,y)=>x-y);
}

// After cutting at the moving strip ends, the integral of u^j times
// a quadratic width is a polynomial of degree at most j+3 in x. Eight
// interior values determine all five starting-depth moments on the arc.
const interpolation=Array.from({length:8},(_,i)=>{
  const angle=Math.PI*(i+.5)/8;
  return {t:(1-Math.cos(angle))/2,weight:(i%2 ? -1 : 1)*Math.sin(angle)};
});
function interpolateDepth(samples,t,depths) {
  depths.fill(0);
  let total=0;
  for(let i=0;i<8;i++) {
    const dx=t-interpolation[i].t;
    if(Math.abs(dx)<=4*Number.EPSILON) { depths.set(samples[i]); return; }
    const w=interpolation[i].weight/dx;
    for(let k=0;k<5;k++) depths[k]+=w*samples[i][k];
    total+=w;
  }
  for(let k=0;k<5;k++) depths[k]/=total;
}

// For a quadratic section shift the range along a chord is |z| outside
// the turning interval. Inside, its extremum adds (k-|z|)²/(4k).
function diskMoments(span,disk,active,passive,p,Q,band,work) {
  work.diskIntegrals++;
  const a=active*disk,b=passive*disk,k=Math.abs(Q)*span*span;
  const intercept=span*(p+Q*span),slope=2*Q*span*(1-span);
  const thresholds=[-k,0,k],activeBand=band?.axis===0,passiveBand=band?.axis===1;
  // Invert the excursion at a specified width. Include both the support
  // edges and the boundaries where a change of support needs a bound.
  for(const level of activeBand ? [1-band.radius,1+band.radius] : [1]) {
    if(level<k/4) continue;
    const root=level>=k ? level : 2*Math.sqrt(level*k)-k;
    thresholds.push(-root,root);
  }
  const xs=a && !passiveBand ? thresholds.flatMap(z=>[(intercept-z)/a,(intercept+slope-z)/a]) : [];
  const minZ=passiveBand && b>0 ? Math.max(0,(1-band.radius)/b) : 0;
  const maxZ=activeBand || !b ? Infinity : (passiveBand ? 1+band.radius : 1)/b;
  const moments=emptyMoments(),depths=new Float64Array(5);
  if(minZ>=1 || (passiveBand && !b && band.radius<1)) return moments;
  for(const z of [minZ,maxZ]) if(z>0 && z<1) {
    const edge=Math.sqrt((1-z)*(1+z)); xs.push(-edge,edge);
  }
  const rawWidth=z=>{
    const v=Math.abs(z);
    return 1-v-(v<k ? (k-v)**2/(4*k) : 0);
  };
  function startMoments(x) {
    const z=intercept-a*x,out=new Float64Array(5);
    const strips=cuts(slope ? thresholds.map(v=>(v-z)/slope) : [],0,1);
    for(let l=1;l<strips.length;l++) {
      const u=strips[l-1],du=strips[l]-u,z0=z+slope*u,z1=z+slope*strips[l],mid=(z0+z1)/2;
      work.startStrips++;
      const width=rawWidth(mid);
      if(activeBand ? Math.abs(width)>band.radius : width<=0) continue;
      const left=activeBand ? 1 : Math.max(0,rawWidth(z0)),right=activeBand ? 1 : Math.max(0,rawWidth(z1));
      const quadratic=!activeBand && Math.abs(mid)<k ? -((slope*du)**2)/(4*k) : 0;
      const control=(left+right-quadratic)/2;
      // Exact positive Bernstein moments of the strip width. Each pass
      // multiplies the test polynomial by the starting coordinate u+du*t.
      const v=Array.from({length:5},(_,j)=>du*(2*left/((j+1)*(j+2))+2*control/(j+2)+right)/(j+3));
      for(let k=0;k<5;k++) {
        out[k]+=v[0];
        for(let j=0;j<4-k;j++) v[j]=u*v[j]+du*v[j+1];
      }
    }
    return out;
  }
  const edges=cuts(xs,-1,1);
  for(let j=1;j<edges.length;j++) {
    const lo=edges[j-1],width=edges[j]-lo;
    if(Math.sqrt(1-(lo+width/2)**2)<=minZ) continue;
    const samples=passiveBand ? null : interpolation.map(({t})=>startMoments(lo+width*t));
    if(samples?.every(row=>row[0]===0)) continue;
    if(passiveBand) for(let k=0;k<5;k++) depths[k]=1/(k+1);
    for(const [phi,wp] of arcRule(Math.asin(lo),Math.asin(edges[j]),15)) {
      work.diskNodes++;
      const x=Math.sin(phi),c=Math.cos(phi),upper=Math.min(c,maxZ);
      if(samples) interpolateDepth(samples,(x-lo)/width,depths);
      const xp=[1,x,x*x,x**3,x**4];
      const zp=[0,2,4].map(j=>2*wp*c*((upper**(j+1)-minZ**(j+1))/(j+1)-
        (band ? 0 : b*upper**(j+2)/(j+2))));
      for(const [id,i,j,k] of powers) moments[id]+=xp[i]*zp[j/2]*depths[k];
    }
  }
  return moments;
}

// Coefficients of each pair test extension in the common monomials
// x^i z^j u^k on the unit disk and starting-depth interval.
function extensionCoefficients(frame,s,extension,e,f,d,disk) {
  const span=d/frame.height,n=scale(frame.n,d),x=scale(e,disk),z=scale(f,disk);
  function sample(r,jump=zero()) {
    const row=new Float64Array(6);
    extension(r,jump,row); return row;
  }
  const base=sample(n),xt=sample(x),zt=sample(z);
  const nx=sample(plus(n,x)),nz=sample(plus(n,z)),xz=sample(plus(x,z));
  const rows=Array.from({length:6},()=>new Float64Array(12));
  for(let i=0;i<5;i++) rows[i].set([base[i],nx[i]-base[i]-xt[i],nz[i]-base[i]-zt[i],xt[i],xz[i]-xt[i]-zt[i],zt[i]]);
  const jump=u=>{
    const t=frame.t0+frame.dt*(1-span)*u;
    return sub(cubicAt(s.velocity,t+frame.dt*span),cubicAt(s.velocity,t));
  };
  const j0=jump(0),j1=jump(1),jh=jump(.5);
  const linear=j0.map((a,i)=>4*(jh[i]-a)-(j1[i]-a));
  const quad=sub(sub(j1,j0),linear);
  for(const [j,at] of [[j0,0],[linear,6],[quad,9]])
    rows[5].set([dot(n,j),dot(x,j),dot(z,j)],at);
  return rows;
}

function contract(target,rows,moments,weight) {
  for(let i=0;i<rows.length;i++) {
    const dual=new Float64Array(12);
    for(let k=0;k<12;k++) if(rows[i][k])
      for(let l=0;l<12;l++) dual[l]+=rows[i][k]*moments[products[k][l]];
    for(let j=0;j<=i;j++) {
      let v=0;
      for(let l=0;l<12;l++) v+=dual[l]*rows[j][l];
      target[i][j]+=weight*v;
    }
  }
}

export function boundedChartMetric(frame,s,R,extension) {
  const {powers:shift,dual,height:H}=frame;
  const size=([p,q,c])=>Math.abs(p)+2*Math.abs(q)+3*Math.abs(c);
  const order=size(shift[1])>size(shift[0]) ? 1 : 0;
  const other=1-order,e=normalise(dual[order]),f=cross(frame.n,e);
  const A=length(dual[order]),B=Math.abs(dot(dual[other],f));
  const [p,Q,c]=shift[order],[p2,q2,c2]=shift[other];
  const dMax=Math.min(R/H,1),aMin=1-R*A-dMax*Math.max(Math.abs(p),Math.abs(p+2*Q)),bMin=1-R*B;
  const omitted=3*dMax*Math.abs(c)+dMax*(Math.abs(p2)+2*Math.abs(q2)+3*Math.abs(c2))+R*Math.abs(dot(dual[other],e));
  const ratio=R/H;
  const spanAt=q=>2*ratio*q/(1+q*q);
  function variation(lo,hi) {
    const den=1+lo*lo,d1=2*ratio*(1-lo*lo)/den**2,d2=12*ratio*hi/den**3;
    const dx=4*R*hi/den**2,ddx=4*R*Math.max(Math.abs(3*hi*hi-1),Math.abs(3*lo*lo-1))/den**3;
    // The derivative of a chord shift in span is multiaffine in start,
    // span and the sum of its extremizing fractions. Bound its vertices.
    const slope=Math.max(Math.abs(p),Math.abs(p+2*Q),...[lo,hi].flatMap(q=>{
      const d=spanAt(q); return [Math.abs(p+4*Q*d),Math.abs(p+2*Q*(1-2*d))];
    }));
    const la=slope*d1+A*dx,lb=B*dx;
    // For any two fractions l,j in [0,1], |(l-j)(l+j-2u)| <= 1.
    const curvature=slope*d2+2*Math.abs(Q)*d1*d1+(A+B)*ddx+2*la*lb;
    return {la,lb,curvature};
  }
  const qMax=Math.tan(.5*Math.asin(Math.min(H/R,1)));
  const work={diskIntegrals:0,diskNodes:0,startStrips:0,depthNodes:0};
  const cache=new Map(),whole=diskMoments(0,0,0,0,0,0,null,work);
  const measure=(q,band)=>diskMoments(2*ratio*q/(1+q*q),R*(1-q*q)/(1+q*q),A,B,p,Q,band,work);
  const at=q=>{
    if(!cache.has(q)) cache.set(q,measure(q));
    return cache.get(q);
  };
  return panels=>{
    const middle=square(),error=square(),delta=qMax/panels;
    for(let j=0;j<panels;j++) {
      const lo=qMax*j/panels,hi=qMax*(j+1)/panels,mid=(lo+hi)/2;
      const left=at(lo),right=at(hi),center=at(mid);
      const {la,lb,curvature}=variation(lo,hi);
      const halfGap=emptyMoments(),margin=curvature*delta*delta;
      // If a raw width crosses zero, the clipped product lies in [0,L*h]
      // over this entire panel. Only disk points within L*h/2 of that
      // edge at mid-depth can do so. Integrate their measure separately.
      const activeEdge=aMin>0 ? null : measure(mid,{axis:0,radius:la*delta/2});
      const passiveEdge=bMin>0 ? null : measure(mid,{axis:1,radius:lb*delta/2});
      for(let k=0;k<halfGap.length;k++) {
        // L - B*h²/8 <= W <= L + 2*(Wmid-Lmid) + B*h²/4.
        halfGap[k]=center[k]-(left[k]+right[k])/2+whole[k]*(margin/4+omitted+64*precision*(1+margin+delta*(la+lb)))
          +3*delta*(la*(activeEdge?.[k] ?? 0)+lb*(passiveEdge?.[k] ?? 0));
      }
      for(const [v,w] of depthRule(lo,hi)) {
        work.depthNodes++;
        const q=lo+delta*v,den=1+q*q,d=2*R*q/den,disk=R*(1-q*q)/den;
        const weight=w*delta*2/den*disk**3*(1-d/H)*H*frame.area;
        const rows=extensionCoefficients(frame,s,extension,e,f,d,disk);
        const estimate=emptyMoments();
        for(let k=0;k<estimate.length;k++)
          estimate[k]=center[k]+(v-.5)*(right[k]-left[k]);
        contract(middle,rows,estimate,weight); contract(error,rows,halfGap,weight);
      }
    }
    for(let i=0;i<6;i++) for(let j=0;j<i;j++) {middle[j][i]=middle[i][j]; error[j][i]=error[i][j];}
    return {middle,error,panels,work:{...work}};
  };
}
