// Integrate in relative displacement r=y-x. In a common orthogonal frame
// the fiber A intersect (B-r) of two boxes is a product of three intervals.
// The sphere then clips a piecewise polynomial in only three variables.
import { cross, dot, length, normalise, plus, scale, sub } from './geometry.js';
import { slabBallMoments } from './ball-sections.js';
import { ballMomentCache, cartesianMoments } from './ball-moments.js';
import { axes, coordinate } from './volume-moments.js';

function normals(block) {
  const out=[];
  for(const poly of block.polygons) {
    let largest=[0,0,0];
    for(let i=1;i+1<poly.length;i++) {
      const n=cross(sub(poly[i],poly[0]),sub(poly[i+1],poly[0]));
      if(length(n)>length(largest)) largest=n;
    }
    if(length(largest)) out.push(normalise(largest));
  }
  return out;
}

function commonFrame(a,b) {
  const first=normals(a), u=first[0];
  if(!u) return null;
  const v=first.find(n=>Math.abs(dot(n,u))<64*Number.EPSILON);
  if(!v) return null;
  const w=normalise(cross(u,v)), frame=[u,normalise(cross(w,u)),w];
  return [...first,...normals(b)].every(n=>frame.some(axis=>length(cross(n,axis))<=64*Number.EPSILON)) ? frame : null;
}

function multiply(a,b) {
  const c=new Float64Array(a.length+b.length-1);
  for(let i=0;i<a.length;i++) for(let j=0;j<b.length;j++) c[i+j]+=a[i]*b[j];
  return c;
}

function intervalPower(x,y,width,p,q,L,M) {
  // X=cx+u/L, Y=cy+u/M on a fiber of width w. Odd centered moments
  // vanish and the mean of u^k is (w/2)^k/(k+1) for even k.
  const choose=[[1],[1,1],[1,2,1],[1,3,3,1],[1,4,6,4,1],[1,5,10,10,5,1],[1,6,15,20,15,6,1]];
  const power=(v,n)=>{ let f=[1]; for(let i=0;i<n;i++) f=multiply(f,v); return f; };
  const result=new Float64Array(2+p+q);
  for(let i=0;i<=p;i++) for(let j=0;j<=q;j++) if((i+j)%2===0) {
    const term=multiply(multiply(power(x,p-i),power(y,q-j)),power(width,1+i+j));
    const c=choose[p][i]*choose[q][j]/((i+j+1)*2**(i+j)*L**i*M**j);
    term.forEach((v,k)=>{result[k]+=c*v;});
  }
  return result;
}

function overlapPieces(rangeA,rangeB,centerB,radius,lengthA,lengthB,extended) {
  const cuts=[-1,1];
  for(const a of rangeA) for(const b of rangeB) {
    const t=(b-a)/radius;
    if(t> -1 && t<1) cuts.push(t);
  }
  const knots=[...new Set(cuts)].sort((a,b)=>a-b), pieces=[];
  for(let i=1;i<knots.length;i++) {
    const lo=knots[i-1],hi=knots[i],mid=(lo+hi)/2;
    const lower=rangeA[0]>=rangeB[0]-radius*mid ? [rangeA[0],0] : [rangeB[0],-radius];
    const upper=rangeA[1]<=rangeB[1]-radius*mid ? [rangeA[1],0] : [rangeB[1],-radius];
    const width=[upper[0]-lower[0],upper[1]-lower[1]];
    if(width[0]+width[1]*mid<=0) continue;
    const center=[(upper[0]+lower[0])/2,(upper[1]+lower[1])/2];
    const x=scale(center,1/lengthA), y=[(center[0]-centerB)/lengthB,(center[1]+radius)/lengthB];
    const square=multiply(width,width);
    function second(m,n,L,M) {
      return multiply(width,multiply(m,n).map((v,k)=>v+square[k]/(12*L*M)));
    }
    const moments=[[width,multiply(width,y),second(y,y,lengthB,lengthB)],
      [multiply(width,x),second(x,y,lengthA,lengthB)],[second(x,x,lengthA,lengthA)]];
    function get(p,q) {
      if(moments[p]?.[q]) return moments[p][q];
      if(!extended || p+q>6) throw RangeError('Unsupported box moment degree.');
      moments[p] ??= [];
      return moments[p][q]=intervalPower(x,y,width,p,q,lengthA,lengthB);
    }
    pieces.push({lo,hi,get});
  }
  return pieces;
}

export function displacementForms(A,B,frame,radius,probe=false) {
  const forms=new Map();
  function add(owner,side,common) {
    owner.modes.forEach((m,k)=>{
      const terms=new Map();
      function term(x,y,z,v) {
        const key=x+125*y+15625*z;
        if(v) terms.set(key,(terms.get(key) ?? 0)+v);
      }
      for(let i=0;i<3;i++) {
        if(!common) term(0,0,coordinate[i],side*radius*dot(m[0],frame[i]));
        for(let j=0;j<3;j++) {
          // Velocity derivative in the shared frame, per unit of the
          // owner's dimensionless coordinates.
          const g=frame[j].reduce((s,v,t)=>s+v*dot(m[t+1],frame[i]),0);
          if(common) term(0,0,coordinate[i]+coordinate[j],radius**2*g/owner.length);
          else term(side<0 ? coordinate[j] : 0,side>0 ? coordinate[j] : 0,coordinate[i],side*radius*g);
        }
      }
      forms.set(owner.offset+k,[...terms].filter(([,v])=>v!==0));
    });
  }
  add(A,-1,A===B);
  if(A!==B) add(B,1,false);
  if(probe) add({...A,modes:A.modes.slice(0,6),offset:-6},-1,false);
  return [...forms.values()];
}

const exponents=k=>[k%5,Math.floor(k/5)%5,Math.floor(k/25)];

export function momentMetric(forms,integral) {
  const metric=forms.map(()=>new Float64Array(forms.length));
  for(let i=0;i<forms.length;i++) for(let j=0;j<=i;j++) {
    let sum=0;
    for(const [l,c] of forms[i]) for(const [r,d] of forms[j]) sum+=c*d*integral(l+r);
    metric[i][j]=metric[j][i]=sum;
  }
  return metric;
}

// Restricting the first endpoint to a plane replaces one interval measure
// by evaluation at a single coordinate. All transverse overlap moments
// and the radial cutoff are shared with the volume integral.
function sectionPiece(at,rangeB,centerB,radius,lengthA,lengthB) {
  const lo=Math.max(-1,(rangeB[0]-at)/radius),hi=Math.min(1,(rangeB[1]-at)/radius);
  if(hi<=lo) return [];
  const x=[at/lengthA],y=[(at-centerB)/lengthB,radius/lengthB];
  const moments=[[[1],y,multiply(y,y)],[x,multiply(x,y)],[multiply(x,x)]];
  return [{lo,hi,get:(p,q)=>moments[p][q]}];
}

function boxMoments(block,radius,frame,enclose,section,extended=false) {
  const {a,b,A,B,weight}=block;
  const pieces=frame.map((axis,i)=>{
    function range(block) {
      const values=block.polygons.flat().map(p=>dot(sub(p,A.center),axis));
      return [Math.min(...values),Math.max(...values)];
    }
    const centerB=dot(sub(B.center,A.center),axis);
    if(i===section?.axis) return sectionPiece(section.at,range(b),centerB,radius,A.length,B.length);
    return overlapPieces(range(a),range(b),centerB,radius,A.length,B.length,extended);
  });
  const clippedBox=ballMomentCache(),cells=[];
  for(const x of pieces[0]) for(const y of pieces[1]) for(const z of pieces[2]) {
    const xyz=[x,y,z],lo=xyz.map(p=>p.lo),hi=xyz.map(p=>p.hi);
    if(Math.hypot(...lo.map((v,i)=>Math.max(0,v,-hi[i])))<1) {
      let ball=slabBallMoments(lo,hi) ?? clippedBox(lo,hi);
      if(ball.illConditioned) {
        if(!enclose) return null;
        ball=cartesianMoments(lo,hi);
      }
      cells.push({get:xyz.map(p=>p.get),ball});
    }
  }
  const integrals=new Map();
  function integral(key) {
    if(integrals.has(key)) return integrals.get(key);
    const radix=extended ? 7 : 5,stride=radix**3;
    const unpack=v=>[v%radix,Math.floor(v/radix)%radix,Math.floor(v/(radix*radix))%radix];
    const x=unpack(key),y=unpack(Math.floor(key/stride)),z=unpack(Math.floor(key/(stride*stride)));
    let total=0;
    for(const cell of cells) {
      const [f,g,h]=cell.get.map((get,i)=>get(x[i],y[i]));
      for(let i=0;i<f.length;i++) if(f[i]) for(let j=0;j<g.length;j++) if(g[j]) for(let k=0;k<h.length;k++) if(h[k])
        total+=f[i]*g[j]*h[k]*cell.ball([i+z[0],j+z[1],k+z[2]]);
    }
    const value=weight*radius**3*total;
    integrals.set(key,value);
    return value;
  }
  return integral;
}

export function radialBoxIntegral(block,radius,enclose=false) {
  const {a,b,A,B}=block,frame=commonFrame(a,b) ?? (enclose ? axes : null);
  if(!frame) return null;
  const integral=boxMoments(block,radius,frame,enclose);
  if(!integral) return null;
  return ()=>momentMetric(displacementForms(A,B,frame,radius,block.probe),integral);
}

export function radialBoxMetric(block,radius,enclose=false) {
  return radialBoxIntegral(block,radius,enclose)?.() ?? null;
}


// Integral of r (r·(vB(y)-vA(x))) with the first endpoint on a section.
// The caller owns the trace convention and checks the occupied chords.
// Writing the extension about the same point cancels common translation
// before integration. Only the symmetric gradient contributes to r·G r.
export function radialSectionForce(block,radius,point,normal,{jump,gradient,strain}) {
  const {a,b,A}=block,frame=commonFrame(a,b);
  if(!frame) return null;
  const axis=frame.findIndex(e=>length(cross(e,normal))<=64*Number.EPSILON);
  if(axis<0) return null;
  const at=dot(frame[axis],sub(point,A.center));
  const integral=boxMoments(block,radius,frame,false,{axis,at});
  if(!integral) return null;
  const apply=(g,v)=>g.map(row=>dot(row,v));
  const terms=new Map();
  function term(x,z,c) {
    const key=x+15625*z;
    if(c) terms.set(key,(terms.get(key) ?? 0)+c);
  }
  for(const [j,v] of frame.entries()) {
    term(0,coordinate[j],radius*dot(v,jump));
    for(const [k,w] of frame.entries()) {
      term(coordinate[k],coordinate[j],radius*A.length*dot(v,apply(gradient,w)));
      term(0,coordinate[j]+coordinate[k],radius**2*dot(v,apply(strain,w)));
    }
  }
  let force=[0,0,0];
  for(const [i,v] of frame.entries()) {
    let f=0;
    for(const [key,c] of terms) if(c) f+=radius*c*integral(key+15625*coordinate[i]);
    force=plus(force,v,f);
  }
  return force;
}

// Mixed first variation between all affine velocities and the stored
// cubic remainder. The two endpoint polynomials use the same ball cells
// and the same chord extension as the quadratic metric.
function remainderTerms(o,frame) {
  const {s,velocity,gradient,center}=o.remainder,c=s.velocity;
  const t=dot(s.coordinate,sub(o.center,s.origin)),u=frame.map(axis=>o.length*dot(s.coordinate,axis));
  const diff=v=>v.slice(1).map((p,i)=>sub(p,v[i]));
  const evalAt=v=>{ while(v.length>1) v=v.slice(1).map((p,i)=>plus(v[i],sub(p,v[i]),t)); return v[0]; };
  const d=diff(c),e=diff(d);
  const values=[evalAt(c),scale(evalAt(d),3),scale(evalAt(e),3),diff(e)[0]];
  const terms=new Map();
  let powers=new Map([[0,1]]);
  for(const v of values) {
    const next=new Map();
    for(const [key,coefficient] of powers) {
      terms.set(key,plus(terms.get(key) ?? [0,0,0],v,coefficient));
      for(let i=0;i<3;i++) if(u[i]) {
        const k=key+coordinate[i]; next.set(k,(next.get(k) ?? 0)+u[i]*coefficient);
      }
    }
    powers=next;
  }
  const constant=plus(velocity,gradient.map(row=>dot(row,sub(o.center,center))));
  terms.set(0,sub(terms.get(0),constant));
  frame.forEach((axis,i)=>terms.set(coordinate[i],plus(terms.get(coordinate[i]) ?? [0,0,0],
    gradient.map(row=>dot(row,axis)),-o.length)));
  return terms;
}

export function radialCurveMetric(block,radius) {
  const {A,B,a,b}=block,frame=commonFrame(a,b);
  if(!frame) return null;
  const integral=boxMoments(block,radius,frame,false,undefined,true);
  if(!integral) return null;
  // Squaring a cubic requires radix seven in each endpoint coordinate.
  const stride=343,unit=[1,7,49];
  const pack=k=>dot(exponents(k),unit);
  const toWide=k=>pack(k%125)+stride*pack(Math.floor(k/125)%125)+stride**2*pack(Math.floor(k/15625));
  const byOwner=new Map();
  for(const [owner,sign] of [[A,-1],[B,1]]) if(owner.remainder) {
    const terms=byOwner.get(owner) ?? new Map();
    for(const [power,v] of remainderTerms(owner,frame)) for(const [i,axis] of frame.entries()) {
      const c=sign*radius*dot(v,axis);
      const k=(sign<0 ? 1 : stride)*pack(power)+stride**2*unit[i];
      if(c) terms.set(k,(terms.get(k) ?? 0)+c);
    }
    byOwner.set(owner,terms);
  }
  const curves=[...byOwner.values()].map(m=>[...m].filter(([,c])=>c));
  const affine=displacementForms(A,B,frame,radius).map(f=>f.map(([k,c])=>[toWide(k),c]));
  function product(f,g) {
    let sum=0;
    for(const [k,c] of f) for(const [j,d] of g) sum+=c*d*integral(k+j);
    return sum;
  }
  return {owners:[...byOwner.keys()],rows:curves.map(f=>affine.map(g=>product(f,g))),
    gram:curves.map(f=>curves.map(g=>product(f,g)))};
}
