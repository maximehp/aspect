// Bound radiance divided by index squared. A directed state joins two
// finite interfaces. Fresnel mixing and volume attenuation are convex
// combinations in these units, including across a return to the ball.
import { separatingMediumLength, mediumFlightFamily, displacementProjections, separatedTransmittance } from './medium-separation.js';
import {along,dot,minus,reflect,times,unit} from './region-geometry.js';
import {packedGlazedEnclosures} from './glazed-enclosures.js';
const norm=v=>Math.hypot(...v),eps=2e-6;
const clamp=x=>Math.max(0,Math.min(1,x));
function support(s,n,c,upper){
  return n.reduce((v,x,k)=>v+x*(((x>0)===upper?s.hi:s.lo)[k]-c[k]),0);
}
function extent(s){const c=s.lo.map((v,k)=>(v+s.hi[k])/2);return {c,r:norm(minus(s.hi,c))+eps};}
function pencil(from,to){
  const off=minus(to.c,from.c),D=norm(off),sum=from.r+to.r;
  return {d:unit(off),dr:D>sum?2*Math.sin(.5*Math.asin(sum/D))+eps:2};
}
function coefficientRange(eta,lo,hi){
  const ct=c=>Math.sqrt(Math.max(0,1-eta*eta*(1-c*c)));
  if(eta===1)return {r:[0,0],ct:[lo,hi]};
  if(eta>1 && 1-eta*eta*(1-hi*hi)<-eps)return {r:[1,1],ct:[0,0]};
  const l=ct(lo),h=ct(hi);
  const amplitude=(a,b,c,d)=>{
    if(a+d<=0 || b+c<=0)return [0,1];
    const x=(a-d)/(a+d),y=(b-c)/(b+c);
    return [x*y>0?Math.min(x*x,y*y):0,Math.min(1,Math.max(x*x,y*y))];
  };
  const s=amplitude(eta*lo,eta*hi,l,h),p=amplitude(lo,hi,eta*l,eta*h);
  return {r:[clamp(.5*(s[0]+p[0])-eps),clamp(.5*(s[1]+p[1])+eps)],ct:[l,h]};
}

// Shared geometric flight bounds. No light values, camera coordinates or
// equilibrium coefficients enter this object. Each distance is for the
// whole pair of finite endpoint supports.
export function interfaceFlights(shapes,media,relayExcludes){
  const size = shapes.map(extent), pairs = new Map(), visibility = new Map();
  const work = {
    pencils: 0,
    beerExponentials: 0,
    mediumSeparations: 0,
    positiveMediumSeparations: 0,
    jointFlightImprovements: 0,
    newJointFlights: 0,
    transmittanceReads: 0,
    beerReciprocals: 0,
  };
  const slabs = new WeakMap(),
    attenuations = new Map();
  function airSlabs(gas) {
    if (!slabs.has(gas)) {
      const solids = media.filter((m) => m !== gas);
      slabs.set(gas, {
        axis: displacementProjections(solids, eps),
        joint: mediumFlightFamily(gas, solids, eps),
      });
    }
    return slabs.get(gas);
  }
  function pair(a, b) {
    const id = a.i * shapes.length + b.i;
    if (pairs.has(id)) return pairs.get(id);
    const from = size[a.i], to = size[b.i], range = pencil(from, to);
    const distance = norm(minus(from.c, to.c)), radii = from.r + to.r;
    // Reversing a flight changes its pencil, but traverses the same medium.
    const unordered = Math.min(a.i, b.i) * shapes.length + Math.max(a.i, b.i);
    if (!attenuations.has(unordered)) attenuations.set(unordered, new Map());
    const byMedium = attenuations.get(unordered);
    function transmittance(fold, internal, knownDisplacements = false) {
      const key = 4 * media.indexOf(fold) + 2 * Number(internal) + Number(knownDisplacements);
      work.transmittanceReads++;
      if (byMedium.has(key)) return byMedium.get(key);
      let near = internal ? Math.max(0, distance - radii) : 0;
      const far = distance + radii;
      if (!internal && knownDisplacements && fold.owner < 0 && !fold.faces) {
        work.mediumSeparations++;
        const proof = airSlabs(fold);
        const axis = separatingMediumLength(a, b, fold, proof.axis, eps),
          joint = proof.joint(a, b);
        near = Math.max(axis, joint);
        if (joint > axis) work.jointFlightImprovements++;
        if (joint > 0 && axis === 0) work.newJointFlights++;
        if (near > 0) work.positiveMediumSeparations++;
      }
      const highT = internal ? fold.sigma.map(x => Math.exp(-near * x)) :
        near > 0 ? fold.sigma.map(x => separatedTransmittance(near,x)) : [1, 1, 1];
      const result = { lowT: fold.sigma.map(x => Math.exp(-far * x)), highT };
      work.beerExponentials += internal ? 6 : 3;
      if (!internal && near > 0) work.beerReciprocals += 3;
      byMedium.set(key, result);
      return result;
    }
    pairs.set(id, { ...range, transmittance });
    work.pencils++;
    return pairs.get(id);
  }
  return {shapes,media,pair,visibility,work,relayExcludes};
}
export function interfaceEnvelope(shapes,media,axis,tilt,outer,displaced,prepared){
  const optics=shapes.filter(s=>[1,3,4].includes(s.kind)),boxes=packedGlazedEnclosures(shapes);
  if(!optics.length || shapes.some(s=>![0,1,2,3,4].includes(s.kind)))return;
  const flights=prepared?.shapes===shapes && prepared.media===media ? prepared : interfaceFlights(shapes,media);
  const max=axis.map((_,k)=>Math.min(outer,Math.max(0,
    ...media.map(m=>m.chordSourceMax?.[k]??outer),
    ...shapes.filter(s=>s.kind===0 || s.kind===2).map(s=>s.surfaceUpper?.[k]??outer))*(1+1e-8)+eps));
  const gas=media.find(m=>m.owner<0 && !m.faces);
  if(!gas?.chordSourceMax || media.filter(m=>m.owner<0 && !m.faces).length!==1)return;
  const volumes=media.filter(m=>m!==gas),displacements=displaced?.get(media.indexOf(gas));
  const knownDisplacements=!displacements?.some(base=>!volumes.some(m=>m.base===base));
  if(optics.some(s=>[3,4].includes(s.kind) && !(s.mat[3]>=1)))return;
  for(const [i,m] of volumes.entries()){
    const boundary=shapes.filter(s=>s.mediumIndex===media.indexOf(m));
    if(!displacements?.includes(m.base) || !boundary.length || boundary.some(s=>s.kind!==3) ||
       (m.owner>=0?boundary.length!==1 || boundary[0].i!==m.owner || !(boundary[0].r>0):boundary.length!==m.faces))return;
    if(volumes.slice(0,i).some(t=>!t.c.some((v,k)=>Math.abs(v-m.c[k])>t.half[k]+m.half[k]+eps)))return;
  }
  // A straight leg that crosses a complete finite sheet must visit its
  // port before the proposed destination. For endpoints p,q on opposite
  // sides, the signed side at the plane crossing has numerator
  // -h(q)*side(p)+h(p)*side(q). Its extrema on convex endpoint supports
  // occur at vertex pairs (separately affine). This also works for a
  // curved endpoint using an enclosing box.
  const corners=shapes.map(s=>s.r?Array.from({length:8},(_,i)=>s.lo.map((v,k)=>i&(1<<k)?s.hi[k]:v)):s.v);
  const sheets=shapes.filter(s=>!s.r && s.sides?.length===4 && s.v?.length===4);
  const occlusions=flights.visibility;
  function occluded(a,b){
    const key=Math.min(a.i,b.i)*shapes.length+Math.max(a.i,b.i);
    if(occlusions.has(key))return occlusions.get(key);
    const hit=sheets.some(f=>{
      if(f===a || f===b)return false;
      work.sheetTests++;
      const low=support(a,f.n,f.c,false),high=support(a,f.n,f.c,true);
      const sign=low>eps?1:high< -eps?-1:0;
      if(!sign || (sign>0?support(b,f.n,f.c,true)>= -eps:support(b,f.n,f.c,false)<=eps))return false;
      const P=corners[a.i],Q=corners[b.i];
      return P.every(p=>Q.every(q=>{
        work.sheetVertexPairs++;
        const h=sign*dot(f.n,minus(p,f.c)),j=-sign*dot(f.n,minus(q,f.c));
        // Strict inward margin avoids sharing a zero-depth or rim event.
        return f.sides.every((n,i)=>j*dot(n,minus(p,f.v[i]))+h*dot(n,minus(q,f.v[i]))>
          eps*(h+j)*(1+norm(n)));
      }));
    });
    occlusions.set(key,hit);return hit;
  }
  const rows=[],lookup=new Map(),passive=new Map(),band=Math.sin(tilt)+eps;
  const work={states:0,connections:0,angleExclusions:0,planeExclusions:0,shellExclusions:0,bandExclusions:0,sheetTests:0,sheetVertexPairs:0,occludedConnections:0,relaxations:0};
  const inside=(s,b)=>s.lo.every((v,k)=>v>b.lo[k]+eps && s.hi[k]<b.hi[k]-eps);
  for(const s of optics.filter(s=>s.kind===3 && !s.r)){
    const m=media[s.mediumIndex];
    // Only use the closed convex interior when no foreign material lies
    // in its bounding volume. Otherwise its port keeps the global bound.
    const faces=shapes.filter(z=>z.kind===3 && !z.r && z.mediumIndex===s.mediumIndex);
    const safe=m && faces.length===m.faces && faces.every(z=>z.mat[3]===s.mat[3] &&
      faces.every(t=>t.v.every(p=>dot(z.n,minus(p,z.c))<eps))) &&
      shapes.every(z=>faces.includes(z) || m.c.some((v,k)=>z.lo[k]>v+m.half[k]+eps || z.hi[k]<v-m.half[k]-eps));
    passive.set(s,Boolean(safe));
  }
  function row(prev,s,internal,narrow){
    const key=[prev.i,s.i,+internal,+narrow].join('/');if(lookup.has(key))return lookup.get(key);
    const state={value:max.slice(),prev,s,internal,narrow};lookup.set(key,state);rows.push(state);return state;
  }
  for(const s of optics)for(const t of optics)if(s!==t)for(const narrow of [false,true]){
    row(s,t,false,narrow);
    if(s.kind===3 && !s.r && t.mediumIndex===s.mediumIndex && t.kind===3 && !t.r)row(s,t,true,narrow);
  }
  function connect(st,d,dr,side,insideNext,narrow,reflected=false){
    const {s}=st,n=s.n,ior=insideNext?s.mat[3]:1,absolute=narrow?band/ior:2;
    const targets=[],constant=[0,0,0],owners=[-1,-1,-1],fold=insideNext?media[s.mediumIndex]:gas;
    if(insideNext && !passive.get(s))return {constant:max,targets,owners:[-2,-2,-2]};
    for(const t of shapes){
      if(t===s || insideNext && (t.kind!==3 || t.mediumIndex!==s.mediumIndex))continue;
      work.connections++;
      // d·n_previous <= 0 on a chord leaving that facet. At an
      // internal reflection d·n_current >= 0. If the two outward
      // normals have nonnegative dot product, the reflected direction
      // still has nonpositive previous-normal component. A positive
      // flight back to the previous facet is impossible, even at its rim.
      // Once a ray leaves a supporting face into its exterior open
      // half-space it cannot strike another face of the same convex solid.
      if(!insideNext && passive.get(s) && t.kind===3 && t.mediumIndex===s.mediumIndex){
        work.convexDepartures=(work.convexDepartures??0)+1;continue;
      }
      if(reflected && st.internal && t===st.prev && dot(s.n,t.n)>=0){
        work.wedgeExclusions=(work.wedgeExclusions??0)+1;continue;
      }
      if(side && (side>0?support(t,n,s.c,true)<-eps:support(t,n,s.c,false)>eps)){
        work.planeExclusions++;continue;
      }
      if(!insideNext && boxes.some(b=>inside(s,b) && t.lo.some((v,k)=>v>b.hi[k]+eps || t.hi[k]<b.lo[k]-eps))){
        work.shellExclusions++;continue;
      }
      if(!insideNext && (s.kind===1 || s.kind===4) && flights.relayExcludes?.(st.prev,s,t,reflected)){
        work.finiteRelayExclusions=(work.finiteRelayExclusions??0)+1;continue;
      }
      const leg=flights.pair(s,t),{d:q,dr:r}=leg;
      if(norm(minus(d,q))>dr+r+eps){work.angleExclusions++;continue;}
      if(narrow && Math.abs(dot(axis,q))>r+absolute+eps){work.bandExclusions++;continue;}
      if(t.kind===3 && !t.r && (insideNext?support(s,t.n,t.c,false)>eps:support(s,t.n,t.c,true)<-eps)){
        work.planeExclusions++;continue;
      }
      if(!insideNext && occluded(s,t)){work.occludedConnections++;continue;}
      const local=fold.chordSourceMax.map((v,k)=>v/(ior*ior));
      // Min/max possible travelled lengths over both finite supports.
      const child=lookup.get([s.i,t.i,+insideNext,+narrow].join('/'));
      const {lowT,highT}=leg.transmittance(fold,insideNext,knownDisplacements);
      if(child){targets.push({child,local,lowT,highT});continue;}
      const b=t.surfaceUpper??max;
      for(let k=0;k<3;k++){
        const value=local[k]+Math.max(lowT[k]*(b[k]-local[k]),highT[k]*(b[k]-local[k]));
        if(value>constant[k]){constant[k]=value;owners[k]=t.i;}
      }
    }
    // A ray can leave the scene after traversing the medium.
    for(let k=0;k<3;k++)constant[k]=Math.max(constant[k],fold.chordSourceMax[k]/(ior*ior));
    return {constant,targets,owners};
  }
  for(const st of rows){
    const {prev,s,internal,narrow}=st,inc=flights.pair(prev,s);
    if(s.r){
      const interior=media[s.mediumIndex];
      // Compact exterior states account for all branches of a clear,
      // nonscattering homogeneous ball. Keep the global supply for an
      // embedded object, unknown interior, or emissive/scattering chord.
      const embedded=shapes.some(t=>t!==s && !t.lo.some((v,k)=>v>s.hi[k] || t.hi[k]<s.lo[k]) &&
        (t.r || Math.abs(dot(t.n,minus(s.c,t.c)))<s.r*norm(t.n)));
      if(!interior || interior.scatter || embedded){st.a={constant:max,targets:[],owners:[-2,-2,-2]};st.r=[1,1];continue;}
      st.a=connect(st,[0,0,0],2,0,false,false);st.r=[1,1];continue;
    }
    let side=s.kind===3?(internal?-1:1):
      support(prev,s.n,s.c,false)>eps?1:support(prev,s.n,s.c,true)<-eps?-1:0;
    // The sign is required only for the half-space exclusion; reflection
    // in the plane is independent of that sign.
    const normal=times(s.n,side||1),cs=-dot(inc.d,normal);
    let lo=side?clamp(cs-inc.dr):0,hi=side?clamp(cs+inc.dr):1;
    if(side){
      const lowHeight=support(prev,normal,s.c,false)-eps;
      const far=norm(s.lo.map((v,k)=>Math.max(Math.abs(v-prev.hi[k]),Math.abs(s.hi[k]-prev.lo[k]))))+eps;
      if(far>0)lo=Math.max(lo,clamp(lowHeight/far));
    }
    if(hi<lo){lo=0;hi=1;}
    const eta=internal?s.mat[3]:1/s.mat[3],f=coefficientRange(eta,lo,hi);
    const ax=Math.abs(dot(normal,axis)),invariant=ax===0;
    // Exact axis-parallel normals flip the signed component on reflection.
    const axial=Math.abs(axis.find(v=>Math.abs(v)===1)??0)===1 && ax===1;
    const reflected=narrow && (invariant || axial);
    st.a=connect(st,reflect(inc.d,normal),inc.dr+eps,side,internal,reflected,true);
    if(s.kind===1){st.r=[1,1];st.color=s.mat.slice(0,3);continue;}
    if(s.kind===4){
      st.r=f.r.map(v=>2*v/(1+v));st.tint=s.mat.slice(0,3);
      st.b=connect(st,inc.d,inc.dr,-side,false,narrow);continue;
    }
    st.r=f.r;if(st.r[0]===1)continue;
    // Snell in normal and tangent coordinates. Orthogonal projection is
    // 1-Lipschitz and the transmitted normal component lies in [ct0,ct1].
    const tc=(f.ct[0]+f.ct[1])*.5,tan=along(inc.d,normal,-dot(inc.d,normal));
    const transmitted=along(times(tan,eta),normal,-tc);
    st.b=connect(st,transmitted,eta*inc.dr+(f.ct[1]-f.ct[0])*.5+eps,-side,!internal,narrow && invariant);
  }
  function flight(branch,k){
    let v=branch.constant[k];
    for(const t of branch.targets){
      const delta=t.child.value[k]-t.local[k];
      v=Math.max(v,Math.min(Math.max(t.local[k],t.child.value[k]),
        (t.local[k]+Math.max(t.lowT[k]*delta,t.highT[k]*delta))*(1+1e-10)+1e-10));
    }
    return v;
  }
  function transfer(st,k){
    const a=flight(st.a,k)*(st.color?.[k]??1),b=st.b?flight(st.b,k)*(st.tint?.[k]??1):0;
    const v=b+Math.max(st.r[0]*(a-b),st.r[1]*(a-b));
    return Math.min(max[k],Math.max(a,b),Math.max(0,v)*(1+1e-10)+1e-10);
  }
  // Round upwards on a scalar radiance lattice to seek a supersolution
  // for ALL source-driven paths, including repeated zero-length limits.
  // The lattice bounds light, never spatial position or interface choice.
  for(const st of rows)st.value.fill(0);
  let change=Infinity,rounds=0;
  while(change>0 && rounds<256){
    rounds++;change=0;
    for(const st of rows)for(let k=0;k<3;k++){
      const next=transfer(st,k);work.relaxations++;
      if(next<=st.value[k])continue;
      const step=2**(Math.floor(Math.log2(next))-8);
      const v=Math.min(max[k],Math.ceil(next/step)*step);
      change=Math.max(change,v-st.value[k]);st.value[k]=v;
    }
  }
  // A supersolution dominates the increasing sequence of all finite
  // physical source returns and its limit. A work cap cannot certify it.
  let defect=0;
  for(const st of rows)for(let k=0;k<3;k++)defect=Math.max(defect,transfer(st,k)-st.value[k]);
  if(!(defect<=0))for(const st of rows)st.value=max.slice();
  Object.assign(work,{rounds,change,defect,states:rows.length,verification:3*rows.length});
  function bound(prev,target,narrow){
    if(target.members)return target.members.reduce((v,i)=>v.map((x,k)=>Math.max(x,bound(prev,shapes[i],narrow)[k])),[0,0,0]);
    return lookup.get([prev.i,target.i,0,+narrow].join('/'))?.value??target.surfaceUpper??max;
  }
  function witness(prev,target,k,narrow){
    const start=lookup.get([prev.i,target.i,0,+narrow].join('/')),visited=new Set(),path=[];
    for(let st=start;st && !visited.has(st);){
      visited.add(st);let child,largest=-1;
      const a=flight(st.a,k)*(st.color?.[k]??1),b=st.b?flight(st.b,k)*(st.tint?.[k]??1):0;
      const r=st.r[Number(a>b)],branch=r*a>=(1-r)*b?st.a:st.b;
      if(!branch)break;
      let owner=branch.owners[k];largest=branch.constant[k];
      for(const t of branch.targets){
        const diff=t.child.value[k]-t.local[k],value=t.local[k]+Math.max(t.lowT[k]*diff,t.highT[k]*diff);
        if(value>=largest){largest=value;child=t.child;owner=child.s.i;}
      }
      path.push({from:st.prev.i,at:st.s.i,internal:st.internal,narrow:st.narrow,value:st.value[k],
        reflectionRange:st.r,branch:branch===st.a?'reflection':'transmission',next:owner});
      st=child;
    }
    return path;
  }
  return {bound,max,work,witness,flightWork:{...flights.work}};
}
