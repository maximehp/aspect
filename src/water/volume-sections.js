// Pair force per unit normal distance, integrated over an oriented water
// section. This measures the first variation of the existing pair energy.
import { cross, dot, length, plus, scale, sub, waterline } from './geometry.js';
import { supportOf } from './volume-domain.js';
import { radialSectionForce } from './volume-displacement.js';
import { coordinate } from './volume-moments.js';

const apply=(g,v)=>g.map(row=>dot(row,v));

// About the receiving owner's origin, the relative extension is
// r·[jump + gradient (x-origin)] + r·strain r. Rigid spin cancels.
function relativeField(left,right,origin) {
  const gradient=right.gradient.map((row,i)=>sub(row,left.gradient[i]));
  const strain=right.gradient.map((row,i)=>row.map((v,j)=>(v+right.gradient[j][i])/2));
  const delta=sub(right.velocity,left.velocity);
  const jump=plus(plus(delta,apply(right.gradient,sub(left.center,right.center))),apply(gradient,sub(origin,left.center)));
  return {jump,gradient,strain};
}

// For fully occupied chords inside the radius the integrand is cubic.
// Volume moments eliminate the source, then the degree-three triangle
// formula integrates the remaining polynomial on the receiving section.
function fullForce(polygon,{b,A,B},{jump,gradient,strain}) {
  const moments=b.moments,L=B.length;
  function at(x) {
    const d=sub(B.center,x),v=plus(jump,apply(gradient,sub(x,A.center)));
    return coordinate.map((i,row)=>{
      let value=0;
      for(const [col,j] of coordinate.entries()) {
        const second=k=>d[row]*d[col]*moments[k]+L*(d[row]*moments[j+k]+d[col]*moments[i+k])+L*L*moments[i+j+k];
        const m=second(0);
        value+=m*v[col];
        for(const [axis,k] of coordinate.entries()) if(strain[col][axis])
          value+=strain[col][axis]*(d[axis]*m+L*second(k));
      }
      return value;
    });
  }
  let total=[0,0,0];
  const p=polygon[0];
  for(let i=1;i+1<polygon.length;i++) {
    const q=polygon[i],r=polygon[i+1],a=sub(q,p),b=sub(r,p);
    const area=length(cross(a,b))/2,center=plus(plus(p,a,1/3),b,1/3);
    let local=scale(at(center),-9/16);
    for(const v of [p,q,r]) local=plus(local,at(plus(center,sub(v,center),2/5)),25/48);
    total=plus(total,local,area);
  }
  return total;
}

export function sectionPairWork(parts,reachable,point,normal,radius,coefficient,responses,receiver) {
  for(const v of [point,normal]) if(!Array.isArray(v) || v.length!==3 || !v.every(Number.isFinite))
    throw RangeError('Expected a finite section point and normal.');
  const magnitude=length(normal);
  if(!(magnitude>0 && Number.isFinite(magnitude))) throw RangeError('Expected a nonzero finite section normal.');
  normal=normal.map(v=>v/magnitude);
  let force=[0,0,0];
  if(!coefficient) return {status:'integrated',force};
  const plane={points:[point],normal};
  for(const left of parts) {
    const A=left.owner;
    if(!A.water || (receiver && receiver!==A)) continue;
    // The positive-side trace counts a shared coplanar face only once.
    const d=left.shape.vertices.map(p=>dot(normal,sub(p,point)));
    if(Math.min(...d)>0 || Math.max(...d)<=0) continue;
    const polygon=waterline(left.shape,plane);
    if(polygon.length<3) {
      if(Math.min(...d)<0) return {status:'unresolved',reason:'water section is below geometric precision'};
      continue;
    }
    const coordinates=normal.map((_,i)=>polygon.map(p=>p[i]));
    const cut={polygons:[polygon],min:coordinates.map(x=>Math.min(...x)),max:coordinates.map(x=>Math.max(...x))};
    for(const right of parts) {
      const B=right.owner,l=responses?.get(A.id) ?? A.field,r=responses?.get(B.id) ?? B.field;
      const field=relativeField(l,r,A.center);
      if(field.jump.every(x=>x===0) && field.gradient.every(row=>row.every(x=>x===0)) && field.strain.every(row=>row.every(x=>x===0))) continue;
      const domain=reachable(left,right);
      if(!domain) continue;
      const proof=supportOf(cut,right.block,domain,radius);
      if(proof.status==='empty') continue;
      if(!proof.accessible) return {status:'unresolved',reason:'occupied chords through the section are unproven'};
      const block={A,B,a:left.block,b:right.block,weight:1};
      const value=proof.status==='full' ? fullForce(polygon,block,field) : radialSectionForce(block,radius,polygon[0],normal,field);
      if(!value) return {status:'unresolved',reason:'section integral exceeds the available geometric reduction'};
      force=plus(force,value,coefficient);
    }
  }
  return {status:'integrated',force};
}
