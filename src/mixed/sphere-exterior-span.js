// For a sphere point E and target P(z) on a longitudinal generator, the
// crossing of an exterior depth plane is E + t(P(z)-E). The long axis is
// tangent to the gate, so t is independent of z. Each gate edge and each
// finite core end imposes a linear inequality on z. At fixed z the extrema
// over both enclosing boxes occur at corners (linear-fractional in each
// endpoint). Intersect these intervals before constructing any image roots.
import {along,cross,dot,minus,times} from './region-geometry.js';
import {support} from './exterior-source-field.js';

export function sharedExteriorSpan(ball,box,region,shapes){
  const {n,gate}=region;
  if(support(ball,n,gate.c)[1]>=-1e-5)return;
  const k=box.half.indexOf(Math.max(...box.half)),a=(k+1)%3,b=(k+2)%3;
  const world=box.v[k].findIndex(x=>Math.abs(x)===1);
  // A transverse plane never changes depth along this extrusion. Require
  // exact zeros in the packed frame for this particular reduction.
  if(world<0 || n[world]!==0 || box.v[k].some((x,i)=>i!==world && x!==0) ||
      box.v[a][world]!==0 || box.v[b][world]!==0)return;
  const rails=region.groups.flatMap(g=>g.ids.map(i=>shapes[i]));
  if(rails.some(s=>{
    const j=s.half.indexOf(Math.max(...s.half));
    return Math.abs(s.v[j][world])!==1 || s.v.slice(0,3).some((v,i)=>i!==j && v[world]!==0 ||
      i===j && v.some((x,h)=>h!==world && x!==0));
  }))return;
  const depths=rails.map(s=>{
    const j=s.half.indexOf(Math.max(...s.half));
    return {shape:s,center:s.c[world],half:s.half[j]+s.r,depth:support(s,n,gate.c)};
  });
  const core=box.half[k]+box.r;
  const scale=Math.max(1,...[ball,gate,...rails].flatMap(s=>[...s.c.map(Math.abs),...s.half.map(Math.abs)]));
  const margin=Math.max(1e-4,64*2**-23*scale);
  const dual=box.v.slice(0,3).map((v,j)=>{
    const g=cross(box.v[(j+1)%3],box.v[(j+2)%3]);
    return times(g,1/dot(v,g));
  });
  const side=cross(n,box.v[k]);
  const allEyes=Array.from({length:8},(_,i)=>ball.c.map((v,h)=>v+(i&(1<<h)?ball.r:-ball.r)));
  const targets=[];
  for(const x of [-box.half[a],box.half[a]])for(const y of [-box.half[b],box.half[b]])
    targets.push(along(along(box.c,dual[a],x),dual[b],y));
  // Sweeping a longitudinal generator does not change either of these
  // transverse coordinates. A separated interval excludes the entire rail
  // from every line in this family, on either side of its silhouette.
  const reachable=depths.filter(rail=>{
    if(rail.shape===box && Math.abs(ball.c[world]-rail.center)+ball.r<rail.half-margin)return false;
    const [low,high]=support(rail.shape,side,gate.c);
    let min=Infinity,max=-Infinity;
    for(const e of allEyes){
      const h=dot(n,minus(e,gate.c)),v=dot(side,minus(e,gate.c));
      for(const target of targets){
        const line=minus(target,e),slope=dot(n,line);
        if(slope<=margin)return true;
        for(const depth of rail.depth){
          const q=v+(depth-h)*dot(side,line)/slope;
          min=Math.min(min,q);max=Math.max(max,q);
        }
      }
    }
    return min<=high+margin && max>=low-margin;
  });
  function range(xs,ys,obstacles){
    let lo=-core,hi=core;
    const limit=(h,slope)=>{
      if(slope>0)lo=Math.max(lo,(margin-h)/slope);
      else if(slope<0)hi=Math.min(hi,(margin-h)/slope);
      else if(h<margin)hi=-Infinity;
    };
    for(const e of allEyes){
      if(lo>=hi)break;
      const de=dot(n,minus(e,gate.c));
      for(const x of xs)for(const y of ys){
        const p=along(along(box.c,dual[a],x),dual[b],y);
        const d=minus(p,e),den=dot(n,d),t=-de/den;
        if(!(t>0 && t<1)){hi=-Infinity;break;}
        const q=along(e,d,t);
        gate.sides.forEach((side,i)=>limit(dot(side,minus(q,gate.v[i])),t*dot(side,dual[k])));
        for(const rail of obstacles){
          const half=rail.half;
          for(const depth of rail.depth){
            const f=(depth-de)/den,z=e[world]+f*d[world]-rail.center;
            limit(half+z,f*dual[k][world]);limit(half-z,-f*dual[k][world]);
          }
        }
      }
    }
    if(lo<hi)return {lo,hi};
  }
  const wa=box.half[a],wb=box.half[b],radius=-box.r;
  const whole=range([-wa,wa],[-wb,wb],depths);
  if(!whole)return;
  // A flat join has fixed transverse coordinates. A rounded generator
  // stays within one radius of its core edge. The gate and depth-band
  // tests above apply to their complete length and every sphere point.
  // For a point on the actual side of this convex body, its first transverse
  // hit lies between the sphere exit and that point. Both have longitudinal
  // coordinates in the core. A transverse miss misses the finite body too.
  // Keep a strip at the end for the drawing's binary32 feature transition.
  function lateral(xs,ys){
    const result=range(xs,ys,reachable);
    if(!result)return whole;
    const lo=Math.max(result.lo,-core+margin),hi=Math.min(result.hi,core-margin);
    if(lo>=hi || lo>whole.hi || hi<whole.lo)return whole;
    return {lo:Math.min(whole.lo,lo),hi:Math.max(whole.hi,hi)};
  }
  const common=lateral([-wa-margin/8,wa+margin/8],[-wb-margin/8,wb+margin/8]);
  // No transverse refinement can extend beyond the guarded ends.
  const section=common.lo<=-core+margin && common.hi>=core-margin?()=>common:lateral;
  const sections={};
  for(const x of [-1,1])for(const y of [-1,1]){
    const ca=x*(wa-radius),cb=y*(wb-radius),pad=margin/8;
    const bound=(c,r)=>[c-r-pad,c+r+pad];
    sections[[a,x,y]]=section(bound(x*wa,0),bound(cb,0));
    sections[[b,x,y]]=section(bound(ca,0),bound(y*wb,0));
    sections[['round',x,y]]=section(bound(ca,radius),bound(cb,radius));
  }
  // A flat-face join must be front facing. A cylindrical silhouette must
  // have a normal in its signed quadrant perpendicular to the exit ray.
  // Sweeping the generator along its own axis leaves this cross product
  // unchanged. Enclose all sphere exits and the entire fillet radius.
  const absent=new Set();
  for(const face of [a,b])for(const sign of [-1,1]){
    const toward=sign*dot(box.v[face],minus(ball.c,box.c))-box.half[face];
    if(toward+ball.r*Math.hypot(...box.v[face])< -margin)absent.add('flat/'+face+'/'+sign);
  }
  for(const x of [-1,1])for(const y of [-1,1]){
    const c=along(along(box.c,box.v[a],x*(wa-radius)),box.v[b],y*(wb-radius));
    const v=cross(box.v[k],minus(c,ball.c)),err=2*(ball.r+radius)+margin;
    for(const sign of [-1,1]){
      // The tangent iteration admits seed normals .04 outside a quadrant.
      // Enclose that same tolerance, with an additional rounding allowance.
      const limit= -.041*(Math.hypot(...v)+err);
      if([[a,x],[b,y]].some(([i,h])=>sign*h*dot(box.v[i],v)+Math.hypot(...box.v[i])*err<limit))
        absent.add(['round',x,y,sign].join('/'));
    }
  }
  return {axis:k,...whole,core,gate:gate.i,sections,absent:[...absent],reachableRails:reachable.map(rail=>rail.shape.i)};
}
