// Integrate Cartesian monomials of total degree <= 4 over closed convex
// polyhedra. Coordinates are relative to an owner reference and length.
import { clipHull, cross, dot, plus, scale, sub } from './geometry.js';

export const axes=[[1,0,0],[0,1,0],[0,0,1]];
export const coordinate=[1,5,25];
const factorial=[1,1,2,6,24,120,720,5040];
const powers=[];
for(let d=0;d<=4;d++) for(let x=0;x<=d;x++) for(let y=0;y<=d-x;y++) {
  const z=d-x-y;
  powers.push({i:x+5*y+25*z,parents:[x,y,z].flatMap((degree,axis)=>degree ? [axis] : []),
    weight:6*factorial[x]*factorial[y]*factorial[z]/factorial[d+3]});
}

export function volumeBlock(polygons,reference,length) {
  const points=polygons.flat(), o=points[0];
  const min=axes.map((_,i)=>Math.min(...points.map(p=>p[i])));
  const max=axes.map((_,i)=>Math.max(...points.map(p=>p[i])));
  const inside=plus(o,points.reduce((a,p)=>plus(a,sub(p,o)),[0,0,0]),1/points.length);
  const local=p=>scale(sub(p,reference),1/length);
  const moments=new Float64Array(101);
  for(const face of polygons) for(let j=1;j<face.length-1;j++) {
    const corners=[inside,face[0],face[j],face[j+1]];
    const volume=dot(sub(corners[1],inside),cross(sub(corners[2],inside),sub(corners[3],inside)))/6;
    if(!(volume>0)) continue;
    // Complete homogeneous polynomials of the four barycentric vertices.
    // The simplex integral supplies the factorial weight for each exponent.
    const h=new Float64Array(101); h[0]=1;
    for(const p of corners) {
      const v=local(p);
      for(const {i,parents} of powers) for(const axis of parents) h[i]+=v[axis]*h[i-coordinate[axis]];
    }
    for(const {i,weight} of powers) moments[i]+=volume*weight*h[i];
  }
  if(!(moments[0]>0) || !moments.every(Number.isFinite)) throw RangeError('Unresolved polyhedral volume moments.');
  return {polygons,min,max,moments};
}

export function bisectBlock(block,owner) {
  const widths=sub(block.max,block.min), axis=widths.indexOf(Math.max(...widths));
  const mid=block.min[axis]+widths[axis]/2;
  if(mid===block.min[axis] || mid===block.max[axis]) return null;
  const point=scale(axes[axis],mid);
  const pieces=[1,-1].map(sign=>clipHull(block.polygons,{points:[point],normal:scale(axes[axis],sign)},0));
  if(pieces.some(p=>!p.length)) return null;
  const halves=pieces.map(p=>volumeBlock(p,owner.center,owner.length));
  const mass=block.moments[0];
  if(Math.abs(halves[0].moments[0]+halves[1].moments[0]-mass)>1024*Number.EPSILON*mass) return null;
  return halves;
}

// Each column is a preferred velocity basis at the reference plus its
// derivative in three dimensionless local coordinates.
export function motionModes(water) {
  const zero=()=>[0,0,0], forms=axes.map(v=>[v,zero(),zero(),zero()]);
  for(const spin of axes) forms.push([zero(),...axes.map(r=>cross(spin,r))]);
  if(water) {
    forms.push([zero(),[1,0,0],[0,-1,0],zero()],[zero(),zero(),[0,1,0],[0,0,-1]]);
    for(const [i,j] of [[0,1],[0,2],[1,2]]) {
      const mode=[zero(),zero(),zero(),zero()];
      mode[1+i][j]=1; mode[1+j][i]=1;
      forms.push(mode);
    }
  }
  return forms;
}

export function massMatrix(owner) {
  const ids=[0,...coordinate], {modes,blocks,density}=owner;
  return modes.map(a=>modes.map(b=>{
    let total=0;
    for(let i=0;i<4;i++) for(let j=0;j<4;j++) {
      const product=dot(a[i],b[j]);
      if(product) for(const part of blocks) total+=product*part.moments[ids[i]+ids[j]];
    }
    return density*total;
  }));
}

// Express (uB(y)-uA(x))·(y-x) as a polynomial on the product of the two
// blocks, linear in the motion coefficients. An index is the two local
// monomial indices packed with base 125, so multiplication adds exponents.
export function extensionForms(a,b,probe=false) {
  const d=sub(b.center,a.center), forms=new Map();
  function add(owner,other,first) {
    const self=first ? 1 : 125, opposite=first ? 125 : 1;
    owner.modes.forEach((mode,index)=>{
      const column=owner.offset+index, form=forms.get(column) ?? new Map();
      const term=(k,v)=>{ if(v) form.set(k,(form.get(k) ?? 0)+v); };
      for(let i=0;i<4;i++) {
        const base=i ? self*coordinate[i-1] : 0;
        term(base,(first ? -1 : 1)*dot(mode[i],d));
        for(let j=0;j<3;j++) {
          term(base+self*coordinate[j],mode[i][j]*owner.length);
          term(base+opposite*coordinate[j],-mode[i][j]*other.length);
        }
      }
      forms.set(column,form);
    });
  }
  add(a,b,true); add(b,a,false);
  // Virtual rigid motion at the first endpoint measures force and torque
  // between two passive labels that move in a single affine field.
  if(probe) add({...a,offset:-6,modes:a.modes.slice(0,6)},b,true);
  return [...forms].map(([column,f])=>({column,terms:[...f].filter(([,v])=>v).map(([key,v])=>[key%125,Math.floor(key/125),v])}));
}

export function extensionMetric(forms,left,right,factor) {
  const metric=forms.map(()=>new Float64Array(forms.length));
  for(let i=0;i<forms.length;i++) for(let j=0;j<=i;j++) {
    let sum=0;
    for(const [x,y,c] of forms[i].terms) for(const [u,v,k] of forms[j].terms)
      sum+=c*k*left.moments[x+u]*right.moments[y+v];
    metric[i][j]=metric[j][i]=factor*sum;
  }
  return metric;
}
