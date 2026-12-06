// An opaque finite face can hide a whole segment from every exit of a ball.
// At target Q choose the face normal N pointing toward Q. For any point P
// in the ball write h(P)=N·(P-F), h(Q)>0. At the crossing of the face,
// an inward edge coordinate g has numerator h(Q)g(P)-h(P)g(Q).
// This is affine in P at fixed Q, and affine in Q at fixed P. A ball
// support value and the two segment endpoints suffice for the entire set.
import {along,dot,minus,times} from './region-geometry.js';
import {packedGlazedEnclosures} from './glazed-enclosures.js';

// If both endpoints lie beyond a covered wall, any unbroken continuation
// from the enclosed ball must first cross a finite transmitting opening.
// Relax each opening edge over the whole ball. Along the target segment the
// resulting upper support is affine plus a norm, hence below its secant.
export function openingIntervals(origin,shapes){
  const box=packedGlazedEnclosures(shapes).find(({lo,hi})=>lo.every((x,k)=>
    origin.lo[k]>x+1e-4 && origin.hi[k]<hi[k]-1e-4));
  if(!box)return;
  const gates=[];
  for(const s of shapes){
    if(s.kind!==3 && s.kind!==4 && !s.contactLinks?.length)continue;
    for(let k=0;k<3;k++)for(const sign of [-1,1]){
      const coord=(sign>0?box.hi:box.lo)[k];
      if(s.lo[k]>coord+1e-5 || s.hi[k]<coord-1e-5)continue;
      if(s.r || !s.v.every(p=>p[k]===coord))return;
      gates.push({s,k,sign,coord,h:(origin.c[k]-coord)*sign});
    }
  }
  const guard=1e-4*(1+Math.hypot(...minus(box.hi,box.lo)));
  return (a,b,work)=>{
    if(!box.lo.some((x,k)=>Math.max(a[k],b[k])<x-guard || Math.min(a[k],b[k])>box.hi[k]+guard))return;
    const intervals=[];
    for(const {s,k,sign,coord,h} of gates){
      const d0=(a[k]-coord)*sign,d1=(b[k]-coord)*sign;
      if(Math.max(d0,d1)<-guard)continue;
      let lo=0,hi=1;
      function retain(x,y){
        if(x<0 && y<0){hi=-1;return;}
        if(x<0)lo=Math.max(lo,x/(x-y));
        if(y<0)hi=Math.min(hi,x/(x-y));
      }
      retain(d0+guard,d1+guard);
      for(let j=0;j<s.sides.length && lo<=hi;j++){
        const g=s.sides[j],v=s.v[j],center=dot(g,minus(origin.c,v));
        function upper(q,d){
          const w=dot(g,minus(q,v)),slope=times(g,d);slope[k]-=sign*w;
          const support=origin.r?origin.r*Math.hypot(...slope):Math.max(...origin.v.map(p=>dot(slope,minus(p,origin.c))));
          return d*center-h*w+support+guard*(Math.abs(d)+Math.max(Math.abs(origin.lo[k]-coord),Math.abs(origin.hi[k]-coord))+1)*Math.hypot(...g);
        }
        work.sphereOpeningSupports=(work.sphereOpeningSupports??0)+2;
        retain(upper(a,d0),upper(b,d1));
      }
      if(lo<=hi)intervals.push([Math.max(0,lo-1e-8),Math.min(1,hi+1e-8)]);
    }
    const ranges=[];
    for(const [lo,hi] of intervals.sort((a,b)=>a[0]-b[0])){
      if(ranges.length && lo<=ranges.at(-1)[1])ranges.at(-1)[1]=Math.max(ranges.at(-1)[1],hi);
      else ranges.push([lo,hi]);
    }
    return ranges;
  };
}

const perScene=new WeakMap();
export function sphereEdgeVisibility(ball,shapes,work){
  let balls=perScene.get(shapes);
  if(!balls){balls=new Map();perScene.set(shapes,balls);}
  let field=balls.get(ball);
  if(!field){
    const faces=[];
    for(const s of shapes){
      if(s.r || (s.kind!==0 && s.kind!==2) || s.v.length!==4)continue;
      const delta=minus(ball.c,s.c),signed=dot(delta,s.n),n=times(s.n,-Math.sign(signed));
      const h=-Math.abs(signed),guard=2e-5*(1+ball.r+Math.hypot(...delta));
      if(h+ball.r*Math.hypot(...n)>=-guard)continue;
      faces.push({id:s.i,n,c:s.c,h,guard,edges:s.sides.map((g,j)=>({g,v:s.v[j],at:dot(g,minus(ball.c,s.v[j]))}))});
    }
    field={faces,answers:new Map(),openings:openingIntervals(ball,shapes),ranges:new Map()};balls.set(ball,field);
    work.sphereEdgeVisibilityFields=(work.sphereEdgeVisibilityFields??0)+1;
  }
  function occluder(a,b){
    const aa=a.join(','),bb=b.join(','),key=aa<bb?aa+'/'+bb:bb+'/'+aa;
    if(field.answers.has(key)){
      work.sphereEdgeVisibilityReuses=(work.sphereEdgeVisibilityReuses??0)+1;
      return field.answers.get(key);
    }
    let blocker=-1;
    for(const {id,n,c,h,guard,edges} of field.faces){
      work.sphereEdgePlaneTests=(work.sphereEdgePlaneTests??0)+1;
      const ha=dot(n,minus(a,c)),hb=dot(n,minus(b,c));
      if(Math.min(ha,hb)<=guard)continue;
      function inside(q,depth){
        for(const {g,v,at} of edges){
          work.sphereEdgeSupportTests=(work.sphereEdgeSupportTests??0)+1;
          const gq=dot(g,minus(q,v)),slope=along(times(g,depth),n,-gq);
          const min=depth*at-h*gq-ball.r*Math.hypot(...slope);
          // Bound the denominator from above before imposing a world-distance
          // margin. All four sides must contain the entire crossing strictly.
          if(min<=guard*(depth-h+ball.r*Math.hypot(...n))*Math.hypot(...g))return false;
        }
        return true;
      }
      if(inside(a,ha) && inside(b,hb)){blocker=id;break;}
    }
    field.answers.set(key,blocker);
    return blocker;
  }
  // The minimum edge numerator over a ball is affine minus a norm in
  // the target coordinate. A secant is a lower bound everywhere between
  // its endpoints. Intersect the five positive secants to certify part of
  // a finite edge even if neither endpoint is behind the whole rectangle.
  function exposed(a,b){
    const hidden=[];
    for(const {n,c,h,guard,edges} of field.faces){
      const ha=dot(n,minus(a,c)),hb=dot(n,minus(b,c));
      let lo=0,hi=1;
      function retain(x,y){
        if(x<=0 && y<=0){hi=-1;return;}
        if(x<=0)lo=Math.max(lo,x/(x-y));
        if(y<=0)hi=Math.min(hi,x/(x-y));
      }
      retain(ha-guard,hb-guard);
      for(const {g,v,at} of edges){
        if(lo>=hi)break;
        function lower(q,depth){
          const w=dot(g,minus(q,v));
          return depth*at-h*w-ball.r*Math.hypot(...along(times(g,depth),n,-w))
            -guard*(depth-h+ball.r*Math.hypot(...n))*Math.hypot(...g);
        }
        work.spherePartialEdgeSupports=(work.spherePartialEdgeSupports??0)+2;
        retain(lower(a,ha),lower(b,hb));
      }
      if(lo+2e-8<hi)hidden.push([lo===0?0:lo+1e-8,hi===1?1:hi-1e-8]);
    }
    if(!hidden.length)return;
    const visible=[];let cursor=0;
    for(const [lo,hi] of hidden.sort((a,b)=>a[0]-b[0])){
      if(lo>cursor)visible.push([cursor,lo]);
      cursor=Math.max(cursor,hi);
    }
    if(cursor<1)visible.push([cursor,1]);
    return visible;
  }
  occluder.ranges=(a,b)=>{
    const key=a.join(',')+'/'+b.join(',');
    if(!field.ranges.has(key)){
      const opening=field.openings?.(a,b,work),visible=exposed(a,b);
      if(visible)work.partiallyHiddenSphereEdges=(work.partiallyHiddenSphereEdges??0)+1;
      const kept=visible && opening?visible.flatMap(([lo,hi])=>opening.map(([x,y])=>[Math.max(lo,x),Math.min(hi,y)])
        .filter(([x,y])=>x<y)):visible??opening;
      field.ranges.set(key,kept);
    }
    return field.ranges.get(key);
  };
  return occluder;
}
