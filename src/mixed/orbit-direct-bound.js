// Bound the directly supplied part of a matte receiver on a physical orbit.
// A line from any point of a convex receiving region to a finite lamp crosses
// a separating plane in the convex hull of the corner-pair intersections.
import {along,cross,dot,minus,times} from './region-geometry.js';
import {enclosedPoint,enclosedReflector,exteriorDomains} from './glazed-enclosures.js';
const length=v=>Math.hypot(...v);
function footprint(points,targets,normal,center,stats){
  const a=points.map(p=>dot(normal,minus(p,center))),b=targets.map(p=>dot(normal,minus(p,center)));
  const eps=1e-8*(1+length(center)+Math.max(...b.map(Math.abs)));
  if(!(Math.max(...a)<-eps && Math.min(...b)>eps || Math.min(...a)>eps && Math.max(...b)<-eps))return;
  const cuts=[];
  for(const [i,p] of points.entries())for(const [j,q] of targets.entries()){
    cuts.push(along(p,minus(q,p),a[i]/(a[i]-b[j])));stats.directPlaneCrossings++;
  }
  return cuts;
}
function projectedBound(points,n,sheet){
  const a=minus(sheet.v[1],sheet.v[0]),b=minus(sheet.v[3],sheet.v[0]);
  const diag=minus(sheet.v[2],sheet.v[0]);
  const area=.5*(length(cross(a,diag))+length(cross(diag,b))),ds=Math.max(...points.map(p=>Math.abs(dot(sheet.n,minus(p,sheet.c)))))+1e-5;
  const dr=Math.max(0,...points.flatMap(p=>sheet.v.map(v=>dot(n,minus(v,p))+1e-5)));
  const separation=[0,1,2].map(k=>Math.max(0,Math.min(...points.map(p=>p[k]))-sheet.hi[k]-1e-5,
    sheet.lo[k]-Math.max(...points.map(p=>p[k]))-1e-5));
  const d=length(separation);
  return d>0?Math.min(1,(area+1e-5)*(1+1e-5)*ds*dr/(Math.PI*d**4)):1;
}
function patches(sheet){
  const nu=4,nv=16,parts=[];
  function point(i,j){
    const u=i/nu,v=j/nv;
    return sheet.c.map((_,k)=>(1-u)*((1-v)*sheet.v[0][k]+v*sheet.v[3][k])+
      u*((1-v)*sheet.v[1][k]+v*sheet.v[2][k]));
  }
  for(let j=0;j<nv;j++)for(let i=0;i<nu;i++){
    const v=[point(i,j),point(i+1,j),point(i+1,j+1),point(i,j+1)];
    parts.push({v,c:v[0],n:sheet.n,lo:v[0].map((_,k)=>Math.min(...v.map(p=>p[k]))),
      hi:v[0].map((_,k)=>Math.max(...v.map(p=>p[k])))});
  }
  return parts;
}
// A section through a slat's center lies strictly inside its rounded body.
// A pencil is blocked if its entire cut lies in this section, even when
// the source extends behind the finite slat end. Outer uncertainty stays lit
// for the upper bound. The target patch may be on a gate ahead of the slat.
function blocksPatch(points,target,core,stats){
  const {c,normal,axes,half}=core;
  for(const p of points){
    const a=dot(normal,minus(c,p));
    for(const q of target.v){
      const d=minus(q,p),den=dot(normal,d);
      if(a*den<=0 || Math.abs(den)<1e-7)return false;
      const x=minus(along(p,d,a/den),c);
      stats.directCoreCorners++;
      if(axes.some((axis,k)=>Math.abs(dot(axis,x))>=half[k]-1e-5))return false;
    }
  }
  return true;
}
export function orbitDirectBound(shapes,bank,layout,boxes,stats){
  const paths=Array.from({length:layout.paths},(_,i)=>{
    const [id,fold,portal]=bank.subarray(4*(layout.base+i)),lamp=shapes[id];
    const domains=exteriorDomains(boxes,lamp),mirror=shapes[fold],gate=shapes[portal-1];
    return {lamp,mirror,gate,domains,sealed:mirror && enclosedReflector(domains,mirror)};
  });
  const rounded=shapes.filter(b=>b.r<0),cores=rounded.flatMap(b=>{
    const axes=b.v.slice(0,3),half=b.half.map(v=>v+b.r),normal=axes[half.indexOf(Math.min(...half))];
    return half.every(v=>v>0)?[{c:b.c,axes,normal,half}]:[];
  }),subsets=new Map();
  function pieces(sheet){
    if(!subsets.has(sheet))subsets.set(sheet,patches(sheet));
    return subsets.get(sheet);
  }
  Object.assign(stats,{directPathBounds:0,directDark:0,directPlaneCrossings:0,blockedByCore:0,directSourcePieces:0,directCoreCorners:0,darkSourcePieces:0});
  return (s,side,points)=>{
    const n=times(s.n,side?-1:1),hi=[0,0,0];let active=0;
    for(const {lamp,mirror,gate,domains,sealed} of paths){
      stats.directPathBounds++;
      if(sealed || mirror===s || !mirror && !gate && domains.some(b=>points.every(p=>enclosedPoint(b,p,n,s))))continue;
      // Unsupported folded sources retain the full Lambertian hemisphere.
      let fraction=1;
      if(!mirror){
        if(points.every(p=>lamp.v.every(q=>dot(n,minus(q,p)) < -1e-6)) ||
           points.every(p=>dot(lamp.n,minus(lamp.c,p))>1e-6))continue;
        if(gate){
          if(s.v.every(p=>dot(gate.n,minus(p,gate.c))===0))continue;
          const cuts=footprint(points,lamp.v,gate.n,gate.c,stats);
          if(cuts && gate.sides.some((e,j)=>cuts.every(p=>dot(e,minus(p,gate.v[j]))< -1e-5)))continue;
          // All paths through the actual gate are inside the cone it subtends.
          fraction=projectedBound(points,n,gate);
        }
        let dark=false;
        for(const b of rounded){
          const axes=b.v.slice(0,3),core=b.half.map(x=>x+b.r);
          if(core.some(v=>v<=0))continue;
          // Use a single interior cross-section of the rounded solid. Its
          // core belongs to both the analytic body and the registered hull.
          const k=core.indexOf(Math.min(...core));
          const cuts=footprint(points,lamp.v,axes[k],b.c,stats);
          if(cuts && axes.every((v,i)=>cuts.every(p=>Math.abs(dot(v,minus(p,b.c)))<core[i]-1e-5))){
            dark=true;stats.blockedByCore++;break;
          }
        }
        if(dark)continue;
        const lampFraction=projectedBound(points,n,lamp),sheet=gate && fraction<lampFraction?gate:lamp;
        fraction=Math.min(fraction,lampFraction);
        if(gate && fraction>0){
          const eligible=cores.filter(({c,normal})=>{
            const p=points.map(p=>dot(normal,minus(p,c))),q=lamp.v.map(p=>dot(normal,minus(p,c)));
            return Math.max(...p)<-1e-5 && Math.min(...q)>1e-5 || Math.min(...p)>1e-5 && Math.max(...q)<-1e-5;
          });
          let upper=0;
          for(const piece of pieces(sheet)){
            stats.directSourcePieces++;
            if(sheet===lamp){
              const cut=footprint(points,piece.v,gate.n,gate.c,stats);
              if(cut && gate.sides.some((e,j)=>cut.every(p=>dot(e,minus(p,gate.v[j]))< -1e-5))){
                stats.darkSourcePieces++;continue;
              }
            }
            if(eligible.some(b=>blocksPatch(points,piece,b,stats))){stats.darkSourcePieces++;continue;}
            upper+=projectedBound(points,n,piece);
          }
          fraction=Math.min(fraction,upper);
        }
      }
      active++;
      for(let k=0;k<3;k++)hi[k]+=s.mat[k]*lamp.emission[k]*fraction;
    }
    stats.directDark+=paths.length-active;
    return hi;
  };
}
