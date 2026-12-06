// In the plane of eye, sphere centre and source, theta labels signed impact
// parameter b = radius*sin(theta). After m internal reflections the emerging
// direction turns by -2*theta+2*(m+1)*asin(sin(theta)/ior)-m*pi.
// The two endpoint parallax angles give the finite-distance source equation.
import {dot,cross,minus,plus,times,along,unit} from './region-geometry.js';
import {sphericalRoundedEdges} from './spherical-rounded-edges.js';
import {reflectedApertureCone} from './reflected-aperture-cone.js';
import {openingIntervals,sphereEdgeVisibility} from './sphere-edge-visibility.js';
const half=Math.PI/2,turn=2*Math.PI;
const angularRanges=new Map();
export function significantAngles(ratio,m,cutoff){
  const key=[ratio,m,cutoff].join('/');if(angularRanges.has(key))return angularRanges.get(key);
  function F(theta){
    const c=Math.cos(theta),k=Math.sqrt(1-(ratio*Math.sin(theta))**2);
    return .5*(((ratio*c-k)/(ratio*c+k))**2+((c-ratio*k)/(c+ratio*k))**2);
  }
  function inverse(fn,target,a,b){
    const increasing=fn(b)>fn(a);
    for(let j=0;j<36;j++){const t=(a+b)/2;if((fn(t)<target)===increasing)a=t;else b=t;}
    return (a+b)/2;
  }
  const power=f=>m<0?f:(1-f)**2*f**m,peak=m<0?1:m/(m+2),f0=F(0);
  const low=power(f0)>=cutoff || peak<=f0?0:inverse(F,inverse(power,cutoff,f0,peak),0,half);
  const high=m<0?half:inverse(F,inverse(power,cutoff,Math.max(f0,peak),1),0,half);
  const ranges=low>1e-10?[[-high,-low],[low,high]]:[[-high,high]];angularRanges.set(key,ranges);return ranges;
}
// A smooth monotone image branch admits a much shorter inverse than
// repeated angular bisection. Bracket the root with Newton steps, then
// recover the original dyadic answer, including its tie and rounding law.
function angularInverse(lo,hi,levels,f,g,goal,before,value,slope){
  const start=lo,end=hi,unit=(hi-lo)*2**(-levels);
  let x=lo+(hi-lo)*((goal-f)/(g-f));
  for(let i=0;i<7;i++){
    if(!(x>lo && x<hi))x=(lo+hi)/2;
    const y=value(x);
    if(before(y)){lo=x;f=y;}else{hi=x;g=y;}
    const next=x-(y-goal)/slope(x);
    if(hi-lo<=16*unit)break;
    if(Math.abs(next-x)<8*unit){
      const a=Math.max(lo,next-8*unit),b=Math.min(hi,next+8*unit);
      if(a>lo && before(value(a)))lo=a;
      if(b<hi && !before(value(b)))hi=b;
      break;
    }
    x=next>lo && next<hi?next:lo+(hi-lo)*((goal-f)/(g-f));
  }
  let a=start,b=end;
  for(let j=0;j<levels;j++){
    const mid=(a+b)/2;
    let lower;
    if(mid<=lo && lo!==start)lower=true;
    else if(mid>=hi && hi!==end)lower=false;
    else lower=before(value(mid));
    if(lower)a=mid;else b=mid;
  }
  return (a+b)/2;
}
export function sphericalPointImages(s,eye,q,work,cutoff=1e-5,order,directions=false,branch){
  work.inverseLensQueries=(work.inverseLensQueries??0)+1;work.glassPathReconstructions++;
  const E=minus(s.c,eye.p),L=minus(q,s.c),e=Math.hypot(...E),l=Math.hypot(...L);
  if(e<=s.r || l<s.r-1e-8 || (!l))return new Map();
  const axis=times(E,1/e),lamp=times(L,1/l),parallel=Math.max(-1,Math.min(1,dot(axis,lamp)));
  const lateral=unit(along(lamp,axis,-parallel)),delta=Math.acos(parallel);
  const a=s.r/e,b=Math.min(1,s.r/l),t=1/s.mat[3],result=new Map();
  function reflectance(theta){
    const c=Math.cos(theta),k=Math.sqrt(1-(t*Math.sin(theta))**2);
    return .5*(((t*c-k)/(t*c+k))**2+((c-t*k)/(c+t*k))**2);
  }
  // The maximum of (1-F)^2*F^m is attained at F=m/(m+2).
  // Past this order even a lossless sphere is below the branch cutoff.
  // Reflection and transmission have the same eye/centre/source meridian
  // and endpoint parallax. A caller that needs several adjacent orders
  // constructs that geometry once. An open upper end keeps the original
  // power bound for all remaining internal reflections.
  const first=Array.isArray(order)?order[0]:order??-1;
  const last=Array.isArray(order)?order[1]:order;
  for(let m=first;last===undefined?(m<1 || 4/(m+2)**2*(m/(m+2))**m>=cutoff):m<=last;m++){
    function angle(theta){
      work.sphericalAngleEvaluations=(work.sphericalAngleEvaluations??0)+1;
      const h=Math.sin(theta);
      return Math.asin(a*h)+Math.asin(b*h)-2*theta+
        (m<0?Math.PI:2*(m+1)*Math.asin(t*h)-m*Math.PI);
    }
    function derivative(theta){
      const h=Math.sin(theta),c=Math.cos(theta);
      const term=v=>v===1?1:v*c/Math.sqrt(1-(v*h)**2);
      return term(a)+term(b)-2+(m<0?0:2*(m+1)*term(t));
    }
    let cuts=[-half,half];
    if(derivative(0)>0){
      let v;
      if(t<=1 && derivative(half)<0){
        // At the turning angle the angular derivative vanishes. On the
        // exterior hemisphere its slope is a sum of nonpositive terms.
        const slope=theta=>{
          const h=Math.sin(theta);
          const term=u=>u===1?0:u*(u*u-1)*h/(1-(u*h)**2)**1.5;
          return term(a)+term(b)+(m<0?0:2*(m+1)*term(t));
        };
        v=angularInverse(0,half,34,derivative(0),derivative(half),0,y=>y>0,derivative,slope);
      }else{
        let lo=0,hi=half;
        for(let j=0;j<34;j++){const mid=(lo+hi)/2;if(derivative(mid)>0)lo=mid;else hi=mid;}
        v=(lo+hi)/2;
      }
      cuts=[-half,-v,v,half];
    }
    for(let i=0;i+1<cuts.length;i++){
      if(branch && i!==branch[1])continue;
      for(const [angleLow,angleHigh] of (cutoff>0?significantAngles(t,m,.5*cutoff):[[-half,half]])){
      const start=Math.max(angleLow,cuts[i]),end=Math.min(angleHigh,cuts[i+1]);if(start>=end)continue;
      const f=angle(start),g=angle(end);
      const low=Math.ceil((Math.min(f,g)-delta)/turn),high=Math.floor((Math.max(f,g)-delta)/turn);
      for(let k=low;k<=high;k++){
        if(branch && k!==branch[2])continue;
        const goal=delta+turn*k;work.specularRootSolves++;work.glassPathReconstructions++;
        const theta=angularInverse(start,end,35,f,g,goal,y=>(y<goal)===(f<g),angle,derivative),F=reflectance(theta),w=m<0?F:(1-F)**2*F**m;
        if(w<.5*cutoff)continue;
        const alpha=Math.asin(a*Math.sin(theta)),d=along(times(axis,Math.cos(alpha)),lateral,Math.sin(alpha));
        const z=dot(d,eye.d);if(z<=0)continue;
        const uv=[dot(d,eye.r)/dot(eye.r,eye.r)/z,dot(d,eye.v)/dot(eye.v,eye.v)/z];
        if(directions){
          // The signed impact parameter of the ray outside the sphere is
          // conserved at reflection and across the pair of refractions.
          uv.branchSign=Math.sign(theta);uv.branchSlope=Math.sign(derivative(theta));
          const beta=b*Math.sin(theta),tangent=cross(cross(axis,lateral),lamp);
          uv.direction=along(times(lamp,Math.sqrt(Math.max(0,1-beta*beta))),tangent,-beta);
        }
        result.set([m,i,k].join('/'),uv);work.sphericalImageRoots++;
      }
      }
    }
  }
  return result;
}
export function sphericalSourceImages(s,view,sources,work){
  const out=[];
  for(const lamp of sources){
    const distance=Math.hypot(...minus(lamp.c,s.c)),radius=Math.max(...lamp.v.map(q=>Math.hypot(...minus(q,lamp.c))));
    // Large sources already have visible region witnesses. Isolate a small
    // source image which could be wholly interior to an existing patch.
    if(radius>.05*distance)continue;
    const ring=lamp.v.flatMap((q,i)=>[q,along(q,minus(lamp.v[(i+1)%4],q),.5)]);
    const corners=ring.map(q=>sphericalPointImages(s,view,q,work));
    for(const [key] of corners[0]){
      const poly=corners.map(m=>m.get(key));if(poly.some(q=>!q))continue;
      const xs=poly.map(q=>q[0]),ys=poly.map(q=>q[1]);
      if(Math.min(...xs)>1||Math.max(...xs)<-1||Math.min(...ys)>1||Math.max(...ys)<-1)continue;
      const area=Math.abs(poly.reduce((v,a,i)=>{const b=poly[(i+1)%poly.length];return v+a[0]*b[1]-a[1]*b[0];},0));
      if(area<1e-14){work.unresolvedSubfloatImages++;continue;}
      out.push({poly,key:lamp.i+'/'+key,area});
    }
  }
  return out;
}

// Pull the world edges visible in the solid's view of a thin aperture back
// through the dielectric. Endpoints and interior points obey the same finite
// Snell equation. The segments are incidence events in continuous film.
export function sphericalBoundaryEvents(s,view,shapes,work,sharedSpans,stacks){
  const occluder=sphereEdgeVisibility(s,shapes,work);
  const gates=shapes.filter(t=>t.kind===4 && !t.r),seen=new Map(),segments=new Map();
  const cutoff=.075;
  const gatesOnRay=(p,d)=>gates.some(g=>{
    const slope=dot(g.n,d);if(Math.abs(slope)<1e-12)return false;
    const t=dot(g.n,minus(p,g.c))/slope;
    if(t< -1e-6 || t>Math.hypot(...minus(p,s.c))+s.r)return false;
    const q=along(p,d,-t);
    return g.sides.every((n,i)=>dot(n,minus(q,g.v[i]))>=-1e-5);
  });
  // Higher internal returns can resolve an exterior silhouette even when
  // the principal sphere image is clear. Use the real exit direction at
  // each root to restrict those images to the finite transmitting gate.
  function throughGate(p,roots,rim=false){
    const secondary=sphericalPointImages(s,view,p,work,.012,[1,undefined],true);
    for(const [key,q] of secondary){
      if(!rim && !gatesOnRay(p,q.direction))continue;
      roots.set(key,q);
    }
    return roots;
  }
  const maps=[new Map(),new Map()];
  const normalF=((s.mat[3]-1)/(s.mat[3]+1))**2;
  let lastCentralOrder=0;
  for(let w=(1-normalF)**2*normalF;w>=1e-5;w*=normalF)lastCentralOrder++;
  function projected(p,primary,rim=false,solid=false){
    const key=Number(rim)+'/'+Number(solid)+'/'+p.join(','),cache=maps[Number(primary)];if(cache.has(key))return cache.get(key);
    const roots=primary?sphericalPointImages(s,view,p,work,0,[-1,0]):
      sphericalPointImages(s,view,p,work,cutoff);
    if(rim)throughGate(p,roots,true);
    // Every sphere return reaching the centre of the pupil can show the
    // finite entry/exit edge of another dielectric. Its image is an
    // interface incidence even when there is no intervening thin sheet.
    if(solid && lastCentralOrder>=1){
      for(const [id,q] of sphericalPointImages(s,view,p,work,0,[1,lastCentralOrder]))roots.set(id,q);
      work.solidInterfaceReturnImages=(work.solidInterfaceReturnImages??0)+lastCentralOrder;
    }
    cache.set(key,roots);return roots;
  }
  function segment(p,q,primary){
    const dx=q[0]-p[0],dy=q[1]-p[1],n=Math.hypot(dx,dy);if(n<1e-8)return;
    const lo=p.map((x,k)=>Math.min(x,q[k])),hi=p.map((x,k)=>Math.max(x,q[k]));
    if(hi.some(v=>v< -1)||lo.some(v=>v>1))return;
    const name=[...p,...q].map(x=>Math.round(x*1e7)).join();
    if(!segments.has(name) || primary)segments.set(name,{primary,a:p,b:q,lo,hi,box:[[lo[0],hi[0]],[lo[1],hi[1]]],line:[-dy/n,dx/n,(dy*p[0]-dx*p[1])/n]});
  }
  function track(a,b,ma,mb,level,primary,rim=false,solid=false){
    const mid=times(plus(a,b),.5),mm=projected(mid,primary,rim,solid);
    let refine=false;
    const keys=new Set([...ma.keys(),...mb.keys(),...mm.keys()]);
    for(const key of keys){
      const p=ma.get(key),q=mb.get(key),m=mm.get(key);
      if(!p||!q||!m){refine=true;break;}
      const dx=q[0]-p[0],dy=q[1]-p[1];
      if(Math.abs(dx*(m[1]-p[1])-dy*(m[0]-p[0]))>(primary?1.5e-6:1e-5)*Math.hypot(dx,dy)){
        refine=true;break;
      }
    }
    if(refine && level<(primary?10:7)){
      work.sphereImageEdgeSplits=(work.sphereImageEdgeSplits??0)+1;
      track(a,mid,ma,mm,level+1,primary,rim,solid);track(mid,b,mm,mb,level+1,primary,rim,solid);return;
    }
    for(const [key,p] of ma){
      const q=mb.get(key);if(!q || !mm.has(key))continue;
      segment(p,q,primary);
    }
  }
  function visibleEdge(a,b,primary,rim=false,solid=false){
    if(occluder(a,b)>=0){
      work.hiddenSphereEdges=(work.hiddenSphereEdges??0)+1;
      return;
    }
    const ranges=occluder.ranges(a,b),project=(p,q)=>
      track(p,q,projected(p,primary,rim,solid),projected(q,primary,rim,solid),0,primary,rim,solid);
    if(!ranges || ranges.length===1 && ranges[0][0]===0 && ranges[0][1]===1){project(a,b);return;}
    if(!ranges.length){work.outsideOpeningEdges=(work.outsideOpeningEdges??0)+1;return;}
    work.clippedOpeningEdges=(work.clippedOpeningEdges??0)+1;
    for(const [lo,hi] of ranges)project(lo===0?a:along(a,minus(b,a),lo),hi===1?b:along(a,minus(b,a),hi));
  }
  const initialGlass=work.glassPathReconstructions;
  for(const gate of gates){
    const center=minus(gate.c,s.c);
    const bounds=gate.v.map((a,k)=>{
      const n=unit(cross(minus(a,s.c),minus(gate.v[(k+1)%4],s.c)));
      return dot(n,center)>=0?n:times(n,-1);
    });
    for(const t of shapes){
      if(t===s || t.r>0 || t.emissive)continue;
      const nearSide=Math.sign(dot(gate.n,minus(s.c,gate.c)));
      if(t!==gate && t.vertices.every(q=>nearSide*dot(gate.n,minus(q,gate.c))>1e-6))continue;
      if(bounds.some(n=>t.vertices.every(p=>dot(n,minus(p,s.c)) < -2*s.r)))continue;
      if(dot(center,minus(t.c,s.c))<0 && t!==gate)continue;
      let edges=t.v.map((p,k)=>[p,t.v[(k+1)%t.v.length]]);
      if(t.r<0){
        const side=t.faces.map(f=>dot(f.slice(0,3),s.c)-f[3]);
        edges=t.edges.filter(e=>Math.max(side[e.left],side[e.right])>=-s.r &&
          Math.min(side[e.left],side[e.right])<=s.r).map(e=>[e.a,e.b]);
      }
      for(const [a,b] of edges){
        const k=[a.join(),b.join()].sort().join('/');if(seen.has(k))continue;
        seen.set(k,true);
        const span=sharedSpans?.get(t.i),keep=(a,b)=>visibleEdge(a,b,false);
        if(!span){keep(a,b);continue;}
        const axis=t.v[span.axis],za=dot(axis,minus(a,t.c)),zb=dot(axis,minus(b,t.c));
        if(Math.max(za,zb)<=span.lo || Math.min(za,zb)>=span.hi){keep(a,b);continue;}
        work.sharedExteriorHullEdges=(work.sharedExteriorHullEdges??0)+1;
        const crossing=z=>along(a,minus(b,a),(z-za)/(zb-za));
        for(const [p,z] of [[a,za],[b,zb]]){
          if(z<span.lo)keep(p,crossing(span.lo));
          if(z>span.hi)keep(p,crossing(span.hi));
        }
      }
    }
  }
  const hullGlass=work.glassPathReconstructions-initialGlass;
  let roundedGlass=0;
  // An unfolded finite sheet may be seen directly in the sphere, even
  // when the surrounding region's central ray sees a different surface.
  // Its two principal sphere images follow the complete authored boundary.
  const edges=new Set();
  const covered=new Set(stacks?.flatMap(stack=>stack.members.slice(0,-1)));
  for(const t of shapes){
    if(t.r<0){
      const exterior=gates.some(g=>{
        const sign=Math.sign(dot(g.n,minus(s.c,g.c)));
        return t.vertices.some(q=>sign*dot(g.n,minus(q,g.c))<=1e-6);
      });
      const before=work.glassPathReconstructions,cache=new Map();
      function images(p,branchKey){
        const key=p.join('/');
        if(branchKey===undefined){
          if(!cache.has(key)){
            const roots=sphericalPointImages(s,view,p,work,0,[-1,0],true);
            cache.set(key,exterior?throughGate(p,roots):roots);
          }
          return cache.get(key);
        }
        // Tangency refinement continues a named monotone root. A fold
        // loses that key; other roots cannot replace it. Preserve the
        // original angular bracket, cutoff, dyadic rounding and gate test.
        if(cache.has(key))return cache.get(key).get(branchKey);
        const id=branchKey+'@'+key;
        if(!cache.has(id)){
          const branch=branchKey.split('/').map(Number),order=branch[0];
          const roots=sphericalPointImages(s,view,p,work,order>0?.012:0,order,true,branch);
          const root=roots.get(branchKey);
          cache.set(id,root && (order<=0 || gatesOnRay(p,root.direction))?root:null);
          work.namedTangentQueries=(work.namedTangentQueries??0)+1;
        }
        return cache.get(id);
      }
      sphericalRoundedEdges(t,images,segment,work,sharedSpans?.get(t.i),images);
      roundedGlass+=work.glassPathReconstructions-before;
    }
    if(t.r || t===s)continue;
    if(covered.has(t)){
      work.omittedStackEdges=(work.omittedStackEdges??0)+t.v.length;
      continue;
    }
    for(let k=0;k<t.v.length;k++){
      const a=t.v[k],b=t.v[(k+1)%t.v.length],key=[a.join(','),b.join(',')].sort().join('/');
      const rim=gates.some(g=>g===t || g.v.some((v,i)=>[a,b].every(p=>Math.abs(dot(g.n,minus(p,g.c)))<1e-6 &&
        Math.abs(dot(g.sides[i],minus(p,v)))<1e-6)));
      const solid=t.kind===3,edgeKey=Number(rim)+'/'+Number(solid)+'/'+key;if(edges.has(edgeKey))continue;edges.add(edgeKey);
      visibleEdge(a,b,true,rim,solid);
    }
  }
  const planeGlass=work.glassPathReconstructions-initialGlass-hullGlass-roundedGlass;
  // After a sphere ray meets a flat mirror its next visibility change is
  // the sphere image of an unfolded edge. Project the portion admitted by
  // the finite mirror and the full sphere, including off-centre points.
  for(const mirror of shapes.filter(t=>!t.r && (t.kind===1 || t.kind===4))){
    const unfold=reflectedApertureCone(s,mirror,work),admitted=openingIntervals(mirror,shapes),seen=new Set();
    for(const t of shapes){
      if(t===mirror || t.r)continue;
      for(let k=0;k<t.v.length;k++){
        const p=t.v[k],q=t.v[(k+1)%t.v.length];
        const ranges=admitted?.(p,q,work)??[[0,1]];
        if(!ranges.length){work.outsideReflectedOpeningEdges=(work.outsideReflectedOpeningEdges??0)+1;continue;}
        for(const [lo,hi] of ranges){
          const edge=unfold(lo===0?p:along(p,minus(q,p),lo),hi===1?q:along(p,minus(q,p),hi));if(!edge)continue;
          const [a,b]=edge,key=[a.join(),b.join()].sort().join('/');
          if(seen.has(key))continue;seen.add(key);
          const solid=t.kind===3;
          track(a,b,projected(a,true,false,solid),projected(b,true,false,solid),0,true,false,solid);
          work.reflectedReceiverEdges=(work.reflectedReceiverEdges??0)+1;
        }
      }
    }
  }
  for(const [key,n] of Object.entries({hullGlass,roundedGlass,planeGlass,foldedGlass:work.glassPathReconstructions-initialGlass-hullGlass-roundedGlass-planeGlass}))work[key]=(work[key]??0)+n;
  return [...segments.values()];
}
