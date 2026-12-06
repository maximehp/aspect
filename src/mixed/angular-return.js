// Resolvent of the rotation on a clear sphere's interior great circle.
// Angles are turns. A positive mode represents cos(m phi) + i sin(m phi).
const tau=2*Math.PI;
function productError(a,b,product){
  const x=134217729*a,y=134217729*b,ah=x-(x-a),bh=y-(y-b),al=a-ah,bl=b-bh;
  return ((ah*bh-product)+ah*bl+al*bh)+al*bl;
}
function wave(turn){
  let x=turn-Math.round(turn);
  if(x===0)return [1,0];
  if(Math.abs(x)===.5)return [-1,0];
  if(Math.abs(x)===.25)return [0,Math.sign(x)];
  return [Math.cos(tau*x),Math.sin(tau*x)];
}
export function angularReturn(radius,ior,sigma,cosine){
  if(!(Number.isFinite(radius) && radius>0 && Number.isFinite(ior) && ior>=1 && cosine>=0 && cosine<=1) ||
      sigma?.length!==3 || sigma.some(v=>!Number.isFinite(v) || v<0))return;
  const sn=Math.sqrt((1-cosine)*(1+cosine)),st=sn/ior;
  const ct=ior===1?cosine:Math.sqrt((1-st)*(1+st));
  // Near a quarter turn a rounded atan can lose the entire detuning of
  // a resonant mode. Keep the small offset from the nearest cardinal axis.
  const square=ior*ior,c2=cosine*cosine;
  const cosineStep=(2-square-2*c2-productError(ior,ior,square)-2*productError(cosine,cosine,c2))/square;
  const sineStep=2*ct*st;
  const quarter=Math.abs(cosineStep)<sineStep?1:cosineStep>0?0:2;
  const detuning=(quarter===1?Math.atan2(-cosineStep,sineStep):quarter===0?
    Math.atan2(sineStep,cosineStep):-Math.atan2(sineStep,-cosineStep))/tau;
  const turn=quarter*.25+detuning;
  const a=ior*ct,b=ior*cosine;
  const T=ior===1?1:.5*(4*cosine*a/(cosine+a)**2+4*b*ct/(b+ct)**2);
  const R=ior===1?0:.5*(((cosine-a)/(cosine+a))**2+((b-ct)/(b+ct))**2);
  const channels=sigma.map(s=>{
    const depth=2*radius*ct*s,A=Math.exp(-depth);
    const logQ=(T<.5?Math.log1p(-T):Math.log(R))-depth;
    const loss=T+R*(-Math.expm1(-depth)),q=R*A,first=T*T*A;
    return {logQ,loss,q,first,total:first===0?0:first/loss};
  });
  // Sum from exit skip+1 to infinity. For an exterior residual bounded
  // in sup norm by e, its transmitted error is at most mass(skip)*e.
  function mass(skip=0){return channels.map(c=>c.total*(skip?Math.exp(skip*c.logQ):1));}
  function mode(m,phase=0,skip=0){
    if(!Number.isSafeInteger(m) || !Number.isSafeInteger(skip) || skip<0)throw RangeError('Invalid angular mode or exit');
    if(!m)return mass(skip).map(v=>[v,0]);
    const base=((m%4)*quarter)%4*.25,movement=m*detuning;
    const reduced=base+movement;
    const x=reduced-Math.round(reduced),si=wave(x)[1],half=Math.sin(Math.PI*x),s2=2*half*half;
    const [cs,ss]=wave(m*phase+(skip+1)*x);
    return channels.map(({first,q,loss,logQ})=>{
      if(first===0)return [0,0];
      const re=loss+q*s2,im=q*si,den=loss*loss+2*q*s2;
      const w=first*(skip?Math.exp(skip*logQ):1)/den;
      return [w*(cs*re-ss*im),w*(ss*re+cs*im)];
    });
  }
  function applySpectrum(constant,terms,skip=0,residual=[0,0,0]){
    // Move the resolvent onto the coefficients once. Reading the result
    // needs just the original angular modes, independent of return length.
    const weights=mass(skip),dc=constant.map((v,k)=>v*weights[k]);
    const modes=terms.map(({m,cos,sin})=>{
      const z=mode(m,0,skip);
      return {m,cos:z.map(([re,im],k)=>cos[k]*re+sin[k]*im),
        sin:z.map(([re,im],k)=>sin[k]*re-cos[k]*im)};
    });
    return {dc,modes,error:weights.map((w,k)=>w*residual[k]),evaluate(phase){
      const rgb=dc.slice();
      for(const term of modes){
        const [cs,ss]=wave(term.m*phase);
        for(let k=0;k<3;k++)rgb[k]+=term.cos[k]*cs+term.sin[k]*ss;
      }
      return rgb;
    }};
  }
  return {turn,R,T,channels,mass,mode,applySpectrum};
}

// Discounted occupancy of physical angular intervals. For indices j+b*q
// the phase advances by the small signed remainder of q*turn. Each contiguous
// run in an interval is one geometric sum, however many rotations it covers.
export function rotationBlocks(orbit,skip,tolerance,supply,work={}){
  if(!Number.isSafeInteger(skip) || skip<0 || !(tolerance>0) || !(supply>0))return;
  const mass=orbit.mass(skip);
  let span=0;
  for(const [i,ch] of orbit.channels.entries()){
    if(supply*mass[i]<=tolerance)continue;
    const n=ch.logQ===-Infinity?1:Math.ceil(Math.log(tolerance/(mass[i]*supply))/ch.logQ);
    if(!Number.isSafeInteger(n) || n<0 || n>1e8)return;
    span=Math.max(span,n);
  }
  let q=1,cost=Infinity;
  for(let j=1;j<=Math.max(1,Math.ceil(Math.sqrt(span)));j++){
    const delta=Math.abs(j*orbit.turn-Math.round(j*orbit.turn)),estimate=j+span*delta;
    work.periodProposals=(work.periodProposals??0)+1;
    if(estimate<cost){cost=estimate;q=j;}
    if(delta===0)break;
  }
  const step=q*orbit.turn-Math.round(q*orbit.turn);
  // A representable exact period still gets an angular guard below.
  // Tail terms beyond the finite horizon use the same uniform mass bound.
  const tail=orbit.mass(skip+span),guard=64*Number.EPSILON*(1+skip+span+q);
  const factors=orbit.channels.map(c=>({...c,logStep:q*c.logQ}));
  function interval(phase,low,high,work,center){
    const out=[0,0,0],sine=[0,0,0],harmonic=center!==undefined;
    if(high<=low || span===0)return harmonic?{weight:out,sine}:out;
    if(high-low>=1 && !harmonic)return mass.map((v,k)=>v-tail[k]);
    for(let j=0;j<Math.min(q,span);j++){
      const last=Math.floor((span-1-j)/q),x=(phase+(skip+1+j)*orbit.turn)%1,y=x+last*step;
      const begin=Math.ceil(Math.min(x,y)-high),end=Math.floor(Math.max(x,y)-low);
      for(let k=begin;k<=end;k++){
        if(work)work.rangeTests=(work.rangeTests??0)+1;
        let l=0,h=last;
        if(step>0){l=Math.max(l,Math.ceil((low+k-x)/step));h=Math.min(h,Math.ceil((high+k-x)/step)-1);}
        else if(step<0){l=Math.max(l,Math.floor((high+k-x)/step)+1);h=Math.min(h,Math.floor((low+k-x)/step));}
        else if(x<low+k || x>=high+k)continue;
        if(h<l)continue;
        if(work)work.geometricRuns=(work.geometricRuns??0)+1;
        for(const [i,c] of factors.entries()){
          if(c.first===0)continue;
          const n=skip+j+l*q,w=n?Math.exp(c.logQ*n):1;
          const g=c.logStep===0?h-l+1:Math.expm1((h-l+1)*c.logStep)/Math.expm1(c.logStep);
          out[i]+=c.first*w*g;
          if(harmonic){
            const count=h-l+1,angle=x+l*step-center,[cs,ss]=wave(angle);
            if(step===0 || count===1)sine[i]+=c.first*w*g*ss;
            else{
              const u=Math.exp(c.logStep),v=Math.exp(count*c.logStep);
              const br=-Math.expm1(c.logStep)+2*u*Math.sin(Math.PI*step)**2,bi=-u*wave(step)[1];
              const ar=-Math.expm1(count*c.logStep)+2*v*Math.sin(Math.PI*count*step)**2,ai=-v*wave(count*step)[1];
              const den=br*br+bi*bi;
              sine[i]+=c.first*w*(ss*(ar*br+ai*bi)+cs*(ai*br-ar*bi))/den;
            }
          }
        }
      }
    }
    return harmonic?{weight:out,sine}:out;
  }
  return {q,step,span,tail,guard,interval};
}

// For any starting phase, bound the first period of a positive weighted
// sum of interval functions by sweeping their rotated physical endpoints.
// Every subsequent period is a rotation of this sum, scaled by Q^period.
export function uniformRotationBound(orbit,skip,arcs,period,stats){
  const result=[],tail=orbit.mass(skip);
  for(const [i,c] of orbit.channels.entries()){
    if(!tail[i]){result.push(0);continue;}
    const changes=[];let total=0,largest=0;
    const denominator=-Math.expm1(period*c.logQ);
    for(let j=0;j<period;j++){
      const weight=c.loss*(j?Math.exp(j*c.logQ):1)/denominator;
      for(const {l,h,upper} of arcs){
        const amount=weight*upper[i];if(!amount)continue;
        if(h-l>=1){total+=amount;continue;}
        const x=l-j*orbit.turn,start=x-Math.floor(x),end=start+h-l;
        changes.push([start,amount]);
        if(end>=1){total+=amount;changes.push([end-1,-amount]);}
        else changes.push([end,-amount]);
      }
    }
    largest=total;
    // At a coincident endpoint, include both outward-rounded intervals.
    changes.sort((a,b)=>a[0]-b[0] || b[1]-a[1]);
    for(const [,delta] of changes){total+=delta;largest=Math.max(total,largest);}
    stats.rotationBoundEvents=(stats.rotationBoundEvents??0)+changes.length;
    const padding=4*Number.EPSILON*(changes.length+1)*Math.max(1,largest);
    result.push(tail[i]*(largest+padding));
  }
  return result;
}

// Bound all transmitted exits which can land on one finite convex target,
// for ANY initial phase and ANY orbit plane in a cosine interval. Each ray
// to the target lies in the cone subtended by its bounding ball enlarged by
// the glass radius. If j angular advances lie outside the cone's diameter,
// exits k and k+j cannot both supply the target. At most the largest of q
// successive weights can therefore contribute, including the infinite tail.
export function finiteReturnMass(radius,ior,sigma,distance,targetRadius,cosines,skip){
  if(!(radius>0 && ior>1 && distance>0 && targetRadius>=0 && cosines[0]>=0 &&
    cosines[0]<=cosines[1] && cosines[1]<=1 && Number.isSafeInteger(skip) && skip>=0) ||
    sigma.length!==3 || sigma.some(v=>!(v>=0)))return;
  const diameter=distance>radius+targetRadius?Math.asin((radius+targetRadius)/distance)/Math.PI:1;
  const factors=[0,0,0],unrestricted=[0,0,0],counts={intervals:0,separations:0,minGap:Infinity,maxGap:0};
  const ct=c=>Math.sqrt(1-(1-c*c)/ior**2),advance=c=>.5-Math.asin(Math.sqrt((1-c)*(1+c))/ior)/Math.PI;
  function squared(a,b,c,d){
    const low=(a-d)/(a+d),high=(b-c)/(b+c);
    return [low*high<=0?0:Math.min(low*low,high*high),Math.max(low*low,high*high)];
  }
  for(let i=0;i<32;i++){
    const a=cosines[0]+(cosines[1]-cosines[0])*i/32,b=cosines[0]+(cosines[1]-cosines[0])*(i+1)/32;
    const ca=ct(a),cb=ct(b),s=squared(a,b,ior*ca,ior*cb),p=squared(ior*a,ior*b,ca,cb);
    const low=Math.max(0,(s[0]+p[0])*.5-2e-12),high=Math.min(1,(s[1]+p[1])*.5+2e-12);
    const L=advance(a)-2e-12,H=advance(b)+2e-12;
    let gap=1;
    for(;gap<128;gap++){
      counts.separations++;
      // [gap*L,gap*H] touches an integer expanded by the cone diameter.
      if(Math.ceil(gap*L-diameter-2e-12)<=Math.floor(gap*H+diameter+2e-12))break;
    }
    counts.intervals++;counts.minGap=Math.min(counts.minGap,gap);counts.maxGap=Math.max(counts.maxGap,gap);
    for(let k=0;k<3;k++){
      const A=Math.min(1,Math.exp(-2*radius*ca*sigma[k])*(1+1e-12)),q=A*high;
      const r=Math.max(low,Math.min(high,skip/(skip+2))),num=A**(skip+1)*(1-r)**2*r**skip;
      const optimum=Math.max(low,Math.min(high,skip/(skip+1))),mass=A**(skip+1)*(1-optimum)*optimum**skip;
      const bound=j=>q>=1?mass:Math.min(mass,num/(-Math.expm1(j*Math.log(q))));
      factors[k]=Math.max(factors[k],bound(gap)*(1+1e-9));unrestricted[k]=Math.max(unrestricted[k],bound(1)*(1+1e-9));
    }
  }
  return {factors,unrestricted,diameter,counts};
}
