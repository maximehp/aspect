// A rounded box is the sum of its rectangular core and a ball. On a
// cylindrical edge or a spherical corner, apparent contour points have
// n . d = 0, where d is the outgoing ray of the lens at that point.
import {plus,times,dot,cross,along,unit} from './region-geometry.js';

export function sphericalRoundedEdges(box,images,emit,work,shared,namedImage){
  const axes=box.v.slice(0,3),radius=-box.r,core=box.half.map(h=>h-radius);
  const center=offset=>axes.reduce((p,n,k)=>along(p,n,core[k]*offset[k]),box.c);
  function curve(point,slices,axis,section,emitSegment=emit,feature){
    if(shared && axis===shared.axis){
      const span=shared.sections?.[section]??shared;
      const a=.5*(1+span.lo/shared.core),b=.5*(1+span.hi/shared.core);
      work.sharedExteriorGenerators=(work.sharedExteriorGenerators??0)+1;
      const audit=work.roundedFamily?.shape===box.i?work.roundedFamily:null;
      const report=audit && {section,span,retained:[],segments:0,glass:0,inverseRequests:0,rootSolves:0};
      if(report)report.feature=feature;
      if(shared.absent?.includes(feature)){
        work.excludedRoundedGenerators=(work.excludedRoundedGenerators??0)+1;
        if(report){report.excluded=true;audit.generators.push(report);}
        return;
      }
      const record=report?(p,q,primary,branch)=>{
        (report.filmSegments??=[]).push({p,q,branch});report.segments++;emit(p,q,primary);
      }:emit;
      const before=report && [work.glassPathReconstructions,work.inverseLensQueries,work.specularRootSolves];
      if(a>0){
        curve(t=>point(a*t),Math.max(1,Math.ceil(slices*a)),undefined,undefined,record);
        if(report)report.retained.push([-shared.core,span.lo]);
      }
      if(b<1){
        curve(t=>point(b+(1-b)*t),Math.max(1,Math.ceil(slices*(1-b))),undefined,undefined,record);
        if(report)report.retained.push([span.hi,shared.core]);
      }
      if(report){
        report.glass=work.glassPathReconstructions-before[0];
        report.inverseRequests=work.inverseLensQueries-before[1];
        report.rootSolves=work.specularRootSolves-before[2];
        audit.generators.push(report);
      }
      return;
    }
    function trace(a,b,left,right,depth){
      const t=(a+b)/2,mid=point(t),keys=new Set([...left.keys(),...mid.keys(),...right.keys()]);
      let divide=false;
      for(const k of keys){
        const x=left.get(k),y=right.get(k),z=mid.get(k);
        if(!x||!y||!z){divide=true;break;}
        const dx=y[0]-x[0],dy=y[1]-x[1];
        if(Math.abs(dx*(z[1]-x[1])-dy*(z[0]-x[0]))>3e-7*Math.hypot(dx,dy)){divide=true;break;}
      }
      if(divide && depth<10){
        work.roundedCurveSplits=(work.roundedCurveSplits??0)+1;
        trace(a,t,left,mid,depth+1);trace(t,b,mid,right,depth+1);return;
      }
      for(const [key,x] of left){
        const y=right.get(key);if(y && mid.has(key))emitSegment(x,y,true,key);
      }
    }
    let left=point(0);
    for(let j=1;j<=slices;j++){
      const right=point(j/slices);trace((j-1)/slices,j/slices,left,right,0);left=right;
    }
  }
  function tangent(c,normal,valid){
    const result=new Map();
    for(const [key,root] of images(c)){
      let n=normal(root.direction,root.direction),image=root;
      if(!n || !valid(n,.04))continue;
      for(let i=0;i<6;i++){
        const point=along(c,n,radius);
        image=namedImage?namedImage(point,key):images(point).get(key);
        if(!image)break;
        const next=normal(image.direction,root.direction);
        if(!next){image=null;break;}
        if(Math.abs(dot(n,image.direction))<1e-7)break;
        n=next;
      }
      if(image && valid(n,1e-4)){
        result.set(key,image);
        work.roundedTangencies=(work.roundedTangencies??0)+1;
      }
    }
    return result;
  }
  // A front-facing flat patch ends on four generators. The limiting
  // normal there is continuous, but the depth expression changes from a
  // plane to a cylinder. Map these joins through each visible sphere image
  // as well as mapping the outer limb. Local coordinates are dot products
  // with the packed axes, so their inverse uses the reciprocal frame.
  const dual=axes.map((axis,k)=>{
    const n=cross(axes[(k+1)%3],axes[(k+2)%3]);
    return times(n,1/dot(n,axis));
  });
  for(let face=0;face<3;face++)for(const sign of [-1,1]){
    const flat=along(box.c,dual[face],sign*box.half[face]);
    for(const edge of [(face+1)%3,(face+2)%3])for(const side of [-1,1]){
      const length=3-face-edge,base=along(flat,dual[edge],side*core[edge]);
      curve(t=>{
        const roots=new Map();
        for(const [key,q] of images(along(base,dual[length],(2*t-1)*core[length]))){
          if(sign*dot(axes[face],q.direction)<0)roots.set(key,q);
        }
        return roots;
      },2,length,[face,...(face===(length+1)%3?[sign,side]:[side,sign])],emit,'flat/'+face+'/'+sign);
    }
  }
  for(let k=0;k<3;k++){
    const u=(k+1)%3,v=(k+2)%3;
    for(const a of [-1,1])for(const b of [-1,1])for(const side of [-1,1]){
      const mid=[0,0,0];mid[u]=a;mid[v]=b;
      curve(t=>{
        mid[k]=2*t-1;
        return tangent(center(mid),d=>times(unit(cross(axes[k],d)),side),
          (n,tol)=>a*dot(n,axes[u])>=-tol && b*dot(n,axes[v])>=-tol);
      },4,k,['round',a,b],emit,['round',a,b,side].join('/'));
    }
  }
  for(let corner=0;corner<8;corner++){
    const signs=axes.map((_,k)=>corner&(1<<k)?1:-1),c=center(signs);
    curve(t=>tangent(c,(d,ref)=>{
      const a=unit(cross(Math.abs(ref[1])<.8?[0,1,0]:[1,0,0],ref)),b=cross(ref,a);
      const w=plus(times(a,Math.cos(2*Math.PI*t)),times(b,Math.sin(2*Math.PI*t)));
      return unit(along(w,d,-dot(w,d)));
    },(n,tol)=>axes.every((a,k)=>signs[k]*dot(n,a)>=-tol)),16);
  }
}
