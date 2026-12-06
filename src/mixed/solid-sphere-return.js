// A certified tube strikes a homogeneous sphere from outside. On its great
// circle, each interior chord has length 2 r cos(theta) and each return
// advances the normal by pi - 2 theta. Bound the change of the frame and
// angle over the tube; the k-th outgoing direction grows linearly in k.
import {along,cross,dot,minus,reflect,times,unit} from './region-geometry.js';
import {dielectric} from '../optical-operations.js';

export function sphereBeamHit(s,p,d,pr,dr){
  const o=minus(s.c,p),h=Math.hypot(...cross(o,d)),b=dot(o,d),r=s.r;
  const e=pr+Math.hypot(...o)*dr+2e-12;
  if(Math.hypot(...o)<=r+pr || h+e>=r || b<=0)return;
  const z=Math.sqrt(r*r-h*h),low=Math.sqrt(r*r-(h+e)**2),high=Math.sqrt(r*r-Math.max(0,h-e)**2);
  const len=b-z,te=e+Math.max(z-low,high-z);
  if(len<=te)return;
  return {len,te,cosines:[Math.max(0,low/r-2e-12),Math.min(1,high/r+2e-12)]};
}
function circle(s,q,d){
  const n=unit(minus(q,s.c)),c=-dot(d,n),v=along(d,n,c),sn=Math.hypot(...v),u=unit(v);
  const ior=s.mat[3],theta=Math.asin(Math.min(1,sn/ior)),ct=Math.cos(theta),R=dielectric(d,n,1,ior).R;
  function exit(k){
    const a=2*k*theta,sign=k%2?-1:1,x=sign*Math.cos(a),y=sign*Math.sin(a);
    const normal=along(times(n,x),u,-y),tan=along(times(n,y),u,x);
    return {point:along(s.c,normal,s.r),d:along(times(normal,c),tan,sn)};
  }
  return {n,c,sn,ct,R,exit,front:reflect(d,n)};
}

export function sphereReturnTerms(s,medium,q,d,qr,dr,gain,budget,supplyBound,clearChord,prepare,decline=()=>{},stats={},impactCosines,boundFamily){
  if(medium.scatter || medium.owner!==s.i)return decline('sphere medium');
  stats.sphereFrames=(stats.sphereFrames??0)+1;
  const f=circle(s,q,d),ior=s.mat[3],nr=(qr+Math.abs(Math.hypot(...minus(q,s.c))-s.r))/s.r+2e-12,spread=nr+dr+2e-12;
  const halfAngle=x=>Math.asin(Math.min(1,x/2));
  const angularRadius=2*(halfAngle(nr)+halfAngle(dr))+4e-12;
  const theta=Math.atan2(f.sn,f.c);
  const lo=Math.max(impactCosines?.[0]??0,f.c-spread,Math.cos(Math.min(Math.PI/2,theta+angularRadius))-2e-12);
  const hi=Math.min(impactCosines?.[1]??1,f.c+spread,Math.cos(Math.max(0,theta-angularRadius))+2e-12);
  if(hi<lo)return decline('inconsistent impact bounds',{lo,hi});
  const snMin=Math.max(0,f.sn-spread,Math.sqrt(Math.max(0,1-hi*hi))-2e-12);
  if(f.c < -2e-12)return decline('central direction outside incidence hemisphere',{cos:f.c,spread});
  const top=Math.min(1,f.sn+spread,Math.sqrt(Math.max(0,1-lo*lo))+2e-12),ctMin=Math.sqrt(1-(top/ior)**2);
  if(!(ctMin>0))return decline('critical transmission',{top,ior});
  const ctMax=Math.sqrt(1-(snMin/ior)**2);
  function amp(x,y,z,w){return Math.max(Math.abs((x-w)/(x+w)),Math.abs((y-z)/(y+z)))**2;}
  const R=Math.min(1,(amp(lo,hi,ior*ctMin,ior*ctMax)+amp(ior*lo,ior*hi,ctMin,ctMax))/2+2e-12);
  const attenuation=Math.exp(-Math.min(...medium.sigma)*2*s.r*ctMin),ratio=attenuation*R;
  // V = n x d. Both the exit normal and the front-reflected direction
  // rotate by the vector -2k asin(|V|/ior) V/|V|, with a parity sign.
  // Its radial derivative dominates its tangential derivative even at
  // normal incidence. The rotation exponential changes a unit vector by
  // at most the change in its rotation vector (integrate its derivative).
  const rotationError=2*spread/(ior*ctMin),frontError=Math.min(2,dr+2*nr);
  // Relative to n and d, the same exit rotation has different signed
  // angles. Combining them before enclosure preserves cancellation through
  // refraction. The radial and transverse speeds of b(|V|) V/|V| are b'
  // and b(x)/x. The latter is the mean of b' between zero and x.
  function errorFrom(base,m,k){
    if(!lo)return 2;
    const cosFloor=Math.min(lo,Math.max(0,f.c));
    if(!cosFloor)return 2;
    const ctFloor=Math.sqrt(Math.max(0,1-(1-cosFloor*cosFloor)/ior**2));
    const derivative=Math.max(Math.abs(m-2*k/(ior*ctFloor)),Math.abs(m/cosFloor-2*k/ior));
    return Math.min(2,base+derivative*spread+4e-12*(1+k));
  }
  if(!(ratio<1))return decline('unbounded return ratio',{ratio});
  // Half the allocated error covers the entire outstanding internal state.
  // The other half is divided among the retained exterior fields.
  // After k transmitted exits the remaining exterior weights sum to
  // A^(k+1) R^k (1-R)^2/(1-AR) <= A^(k+1) R^k (1-R).
  // This remains valid on the physical hemisphere right up to tangency.
  function tailBound(k){
    const r=Math.min(R,k/(k+1));
    return gain*supplyBound*attenuation**(k+1)*r**k*(1-r);
  }
  let waves=0,tail=tailBound(0);
  let retainedBound=tailBound(256),family;
  if(retainedBound>budget/2 && boundFamily){
    const axis=f.sn>spread?unit(cross(f.n,d)):[0,1,0];
    const tilt=f.sn>spread?Math.asin(Math.min(1,spread/f.sn))+2e-12:Math.PI/2;
    family=boundFamily(s,axis,Math.min(tilt,Math.PI/2),[lo,hi],256);
    if(family){
      stats.tailFamilies=(stats.tailFamilies??0)+1;
      stats.tailTargetTests=(stats.tailTargetTests??0)+family.work.targets;
      retainedBound=Math.min(retainedBound,gain*Math.max(...family.upper));
    }
  }
  if(retainedBound>budget/2){
      waves=256;tail=retainedBound;
      const c=Math.max(lo,Math.min(hi,.001)),ct=Math.sqrt(1-(1-c*c)/ior**2);
      const r=amp(c,c,ior*ct,ior*ct)/2+amp(ior*c,ior*c,ct,ct)/2;
      const a=Math.exp(-Math.min(...medium.sigma)*2*s.r*ct);
      return decline('sphere return budget',{waves,lo,hi,ratio,tail,budget,cosine:c,familyUpper:family?.upper,
        unitSupplyTail:a**(waves+1)*r**waves*(1-r)**2/(1-a*r)});
  }
  while(tail>budget/2){waves++;tail=waves===256?retainedBound:tailBound(waves);}
  const share=budget/(2*(1+waves));
  const front=prepare(q,f.front,qr,frontError,gain*R,share,0);
  if(!front)return;
  const exits=[];let weight=gain*attenuation,previous=q,previousError=qr;
  for(let k=1;k<=waves;k++){
    stats.sphereExitPreparations=(stats.sphereExitPreparations??0)+1;
    const a=f.exit(k),err=Math.min(2,nr+k*rotationError+2e-12,errorFrom(dr,1,k));
    const dirError=Math.min(2,frontError+k*rotationError+2e-12,errorFrom(nr,1,k),errorFrom(dr,2,k));
    if(!clearChord(previous,a.point,Math.max(previousError,s.r*err),k))return;
    previous=a.point;previousError=s.r*err;
    const term=prepare(a.point,a.d,s.r*err,dirError,weight,share,k);
    if(!term)return;
    exits.push(term);weight*=ratio;
  }
  return {tail,front,exits,evaluate(q,d,weight,read,work){
    if(work){
      work.sphereFresnel=(work.sphereFresnel??0)+1;
      work.sphereChordAttenuations=(work.sphereChordAttenuations??0)+3;
    }
    const f=circle(s,q,d),through=medium.sigma.map(v=>Math.exp(-2*s.r*f.ct*v));
    if(!read(front,q,f.front,weight.map(v=>v*f.R)))return false;
    let w=weight.map((v,k)=>v*(1-f.R)**2*through[k]);
    for(const [i,node] of exits.entries()){
      const a=f.exit(i+1);
      if(!read(node,a.point,a.d,w))return false;
      w=w.map((v,k)=>v*through[k]*f.R);
    }
    return true;
  }};
}
