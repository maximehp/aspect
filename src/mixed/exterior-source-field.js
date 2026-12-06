// In the transverse plane of a finite extrusion the oriented line coordinate
// is det(origin - centre, direction). Projecting a rounded rectangular core
// onto that coordinate gives one interval. Translated cores share both its
// width and its line equation. Only the finite ends need a 3D predicate.
import {along,cross,dot,minus,roundedHit,times} from './region-geometry.js';

const count=(work,key,n=1)=>{if(work)work[key]=(work[key]??0)+n;};
const miss=()=>({id:-1,t:1e25,face:-1,n:[0,0,0],side:0});
export function planeHit(s,p,d,work){
  const slope=dot(s.n,d);
  if(Math.abs(slope)<1e-9)return;
  const t=dot(s.n,minus(s.c,p))/slope;
  if(t<=2e-6 || t>=1e25)return;
  const q=along(p,d,t);
  for(let i=0;i<s.sides.length;i++){
    count(work,'outgoingFiniteEdgeTests');
    if(dot(s.sides[i],minus(q,s.v[i]))< -2e-7)return;
  }
  return {id:s.i,t,n:s.n,face:-1,side:Number(slope>0)};
}
function groupBy(items,key){
  const groups=new Map();
  for(const item of items){
    const k=key(item);
    if(!groups.has(k))groups.set(k,[]);
    groups.get(k).push(item);
  }
  return [...groups.values()];
}
function lowerBound(values,target,after){
  let lo=0,hi=values.length;
  while(lo<hi){
    const mid=Math.floor((lo+hi)/2);
    if(after?values[mid]<=target:values[mid]<target)lo=mid+1;
    else hi=mid;
  }
  return lo;
}
// Each group is a union in incident line space. The world-axis choice only
// groups exact translations. An arbitrary oblique edit can make a singleton.
function coverageGroups(boxes){
  const groups=[];
  for(const family of groupBy(boxes,s=>[...s.v.slice(0,3).flat(),...s.half,s.r].join('/'))){
    const span=[0,1,2].map(k=>Math.max(...family.map(s=>s.c[k]))-Math.min(...family.map(s=>s.c[k])));
    const axis=span.indexOf(Math.max(...span));
    for(const row of groupBy(family,s=>s.c.filter((_,k)=>k!==axis).join('/'))){
      row.sort((a,b)=>a.c[axis]-b.c[axis] || a.i-b.i);
      const s=row[0],k=s.half.indexOf(Math.max(...s.half)),u=(k+1)%3,v=(k+2)%3;
      const offsets=row.map(b=>b.c[axis]-s.c[axis]),A=s.v[u],B=s.v[v],L=s.v[k];
      const radius=-s.r,a=s.half[u]-radius,b=s.half[v]-radius,l=s.half[k]-radius;
      groups.push({ids:row.map(s=>s.i),axis,offsets,visit(p,d,work,visit){
        const rel=minus(p,s.c),x=dot(A,rel),y=dot(B,rel),dx=dot(A,d),dy=dot(B,d);
        const moment=x*dy-y*dx,step=A[axis]*dy-B[axis]*dx;
        const width=a*Math.abs(dy)+b*Math.abs(dx)+radius*Math.hypot(dx,dy);
        // Expand before division, including cancellation in the translated
        // coordinate. Uncertain tangencies use the original finite body.
        const guard=64*Number.EPSILON*(1+Math.hypot(...rel)+offsets.at(-1));
        count(work,'coverageIntervals');
        if(Math.abs(moment)>width+guard+Math.abs(step)*offsets.at(-1))return;
        let first=0,end=row.length;
        if(row.length>1 && step!==0){
          const mid=moment/step,half=(width+guard)/Math.abs(step);
          first=lowerBound(offsets,mid-half,false);end=lowerBound(offsets,mid+half,true);
        }
        if(first>=end)return;
        const z=dot(L,rel),dz=dot(L,d),useX=Math.abs(dx)>=Math.abs(dy);
        const slope=useX?dx:dy,extent=(useX?a:b)+radius;
        for(let i=first;i<end;i++){
          count(work,'coverageCandidates');
          const t=offsets[i],distance=Math.abs(moment-t*step);
          if(distance>width+guard)continue;
          let inside=false;
          if(Math.abs(slope)>1e-12){
            const middle=((useX?A:B)[axis]*t-(useX?x:y))/slope,reach=extent/Math.abs(slope);
            const at=z-L[axis]*t+dz*middle,spread=Math.abs(dz)*reach;
            if(middle+reach<0 || Math.abs(at)-spread>l+radius+guard)continue;
            inside=middle-reach>0 && Math.abs(at)+spread<l-guard && distance<width-guard;
          }
          if(visit(row[i],inside))return true;
        }
      }});
    }
  }
  return groups;
}
function support(s,n,c){
  // The packet's local axes can be rounded. Bound a fillet by its outer
  // parallelepiped in the reciprocal frame, not its tessellated hull.
  if(s.r<0){
    const axes=s.v;
    let radius=0;
    for(let i=0;i<3;i++){
      const dual=cross(axes[(i+1)%3],axes[(i+2)%3]);
      radius+=Math.abs(dot(n,dual)/dot(axes[i],dual))*s.half[i];
    }
    const h=dot(n,minus(s.c,c));
    return [h-radius,h+radius];
  }
  if(s.r>0){
    const h=dot(n,minus(s.c,c)),r=s.r*Math.hypot(...n);
    return [h-r,h+r];
  }
  const h=s.v.map(p=>dot(n,minus(p,c)));
  return [Math.min(...h),Math.max(...h)];
}
export function prepareExteriorSources(shapes,work,prior){
  const sources=new Map(),regions=new Map();
  for(const s of shapes)if(s.emissive && !s.r && s.emissionOnly){
    const key=JSON.stringify([s.i,s.c,s.n,s.v,s.sides,s.emission]);
    const old=prior?.sources.get(s.i);
    if(old?.key===key)sources.set(s.i,old);
    else{
      sources.set(s.i,{id:s.i,key,shape:s,rgb:s.emission,intersect(p,d,work){
        count(work,'sourceSupportTests');
        return planeHit(s,p,d);
      }});
      count(work,'sourceFunctionsBuilt');
    }
  }
  for(const gate of shapes.filter(s=>!s.r && s.kind===4 && !s.contactLinks.length)){
    for(const sign of [-1,1]){
      const n=times(gate.n,sign),boxes=[],lights=[];
      let valid=true;
      for(const s of shapes){
        count(work,'exteriorSetupShapeTests');
        if(s===gate)continue;
        const [lo,hi]=support(s,n,gate.c);
        if(hi<=0)continue;
        if(lo<=1e-5 || s.contactLinks.length){valid=false;break;}
        if(s.r<0 && s.kind===0)boxes.push(s);
        else if(sources.has(s.i))lights.push(sources.get(s.i));
        else{valid=false;break;}
      }
      if(!valid || !lights.length || !boxes.length)continue;
      // A blocker in front of EVERY source can mask the emitted term without
      // computing a contact depth, even when blockers overlap.
      const front=Math.min(...lights.map(l=>support(l.shape,n,gate.c)[0]));
      const separate=boxes.every(s=>support(s,n,gate.c)[1]<front-1e-5);
      // visit() uses only these finite solid operands. Keep the union when
      // the lamp or its RGB changes, even if a new gate response is needed.
      const coverageKey=JSON.stringify(boxes.map(s=>[s.i,s.c,s.v.slice(0,3),s.half,s.r]));
      const old=prior?.regions?.get(gate.i)?.find(r=>r.sign===sign && r.coverageKey===coverageKey);
      const groups=old?.groups??coverageGroups(boxes);
      count(work,old?'coverageGroupsReused':'coverageGroupsBuilt',groups.length);
      const region={gate,sign,n,lights,groups,separate,coverageKey,
        accepts(p,d){
          // Right on a shared rim another coplanar sheet can own the first
          // positive crossing from a slightly displaced numerical launch.
          const slope=dot(n,d);
          return slope>1e-8 && Math.abs(dot(n,minus(p,gate.c)))<Math.min(1e-10,1e-6*slope) &&
            gate.sides.every((side,i)=>dot(side,minus(p,gate.v[i]))>1e-6);
        },
        read(p,d,work,emissionOnly=false){
          let best=miss();
          for(const l of lights){
            const h=l.intersect(p,d,work);
            if(h && (h.t<best.t || h.t===best.t && h.id<best.id))best=h;
          }
          if(emissionOnly && (best.id<0 || best.side))return [0,0,0];
          let blocked=false;
          for(const g of groups){
            g.visit(p,d,work,(s,inside)=>{
              if(inside && emissionOnly && separate){blocked=true;return true;}
              count(work,'roundedDepthReads');
              if(!inside)count(work,'finiteBoundaryReads');
              const h=roundedHit(s,p,d,best.t);
              if(h && h.t>2e-6 && (h.t<best.t || h.t===best.t && s.i<best.id))
                best={...h,id:s.i,side:Number(dot(h.n,d)>0)};
              return false;
            });
            if(blocked)break;
          }
          if(emissionOnly)return blocked || best.side?[0,0,0]:sources.get(best.id)?.rgb??[0,0,0];
          return best;
        }};
      if(!regions.has(gate.i))regions.set(gate.i,[]);
      regions.get(gate.i).push(region);
    }
  }
  return {sources,regions};
}
export {support};
