// In the water's affine frame a point is outside a reference face when
// m·(Y-o) - m·D(t) is positive. On each rigid edge t is affine and the
// gap is cubic. This also sees clearance around the rim of a finite face.
import { dot, edgePlanes, length, normalise, plus, scale, signedDistance, sub } from './geometry.js';
import { cubicAt, cubicExtrema, restrict } from './curve-fibers.js';
import { separatedFraction, traceDeficit } from './curve-gap.js';
import { relativePlaneRows } from './volume-carry.js';
import { volumeEdges } from './volume-touch.js';
import { clippedSegment } from './curve-face.js';

function derivative(c,t) {
  const u=1-t;
  return c[0].map((_,i)=>3*(u*u*(c[1][i]-c[0][i])+2*t*u*(c[2][i]-c[1][i])+t*t*(c[3][i]-c[2][i])));
}
export function chartSurface(record,frame,shape) {
  const {s}=record,edges=volumeEdges(shape);
  const eps=4*(shape.tolerance+frame.shape.tolerance)+128*Number.EPSILON*Math.max(...s.displacement.map(length));
  let best;
  for(const face of frame.shape.hull) {
    const m=face.normal,c=s.displacement.map(d=>dot(m,d));
    if(Math.max(Math.abs(c[1]-(2*c[0]+c[3])/3),Math.abs(c[2]-(c[0]+2*c[3])/3))<=eps) continue;
    let gap=Infinity,valid=true;
    const nearby=[];
    for(const [a,v] of edges) {
      const t=dot(s.coordinate,sub(a,s.origin)),dt=dot(s.coordinate,v),dc=restrict(s.displacement,t,t+dt);
      const w=dc.map((d,i)=>dot(m,sub(plus(sub(a,face.points[0]),v,i/3),d)));
      const extrema=cubicExtrema(w),min=Math.min(...extrema.map(e=>e.value));
      gap=Math.min(gap,min);
      if(gap< -eps) {valid=false; break;}
      const add=(p,t,value)=>{
        if(nearby.some(q=>length(sub(q.point,p))<=eps)) return;
        const grad=plus(m,s.coordinate,-dot(m,derivative(s.displacement,t)));
        nearby.push({point:p,normal:scale(normalise(grad),-1),gap:value/length(grad),value});
      };
      if(Math.max(...w)-Math.min(...w)<=eps && Math.abs(dt)<=64*Number.EPSILON*length(v)*length(s.coordinate)) {
        const r=sub(a,dc[0]);
        for(const x of clippedSegment(r,plus(r,v),face,eps)) add(plus(x,dc[0]),t,min);
      } else for(const e of extrema) {
        const u=t+dt*e.t,p=plus(a,v,e.t),x=sub(p,cubicAt(s.displacement,u));
        if(edgePlanes(face).every(side=>signedDistance(side,x)<=eps)) add(p,u,e.value);
      }
    }
    const sites=nearby.filter(q=>q.value<=eps);
    if(valid && (gap>eps || sites.length) && (!best || gap>best.gap))
      best={face,sites,nearby,gap,eps,s,edges};
  }
  return best ?? null;
}

const order=9;
const choose=[[1],[1,1],[1,2,1],[1,3,3,1]];
function product(a,b) {
  const n=a.length-1,m=b.length-1,c=new Float64Array(n+m+1);
  for(let i=0;i<=n;i++) for(let j=0;j<=m;j++)
    c[i+j]+=a[i]*b[j]*choose[n][i]*choose[m][j]/choose[n+m][i+j];
  return c;
}
const norm=v=>Math.max(...v.map(Math.abs));
// A Taylor model in time with Bernstein coefficients on a rigid edge.
// The discarded remainder is bounded by tail * time^9 on the unit interval.
function multiply(a,b) {
  const rows=Array.from({length:order},()=>new Float64Array(a.rows[0].length+b.rows[0].length-1));
  const na=a.rows.map(norm),nb=b.rows.map(norm);
  let tail=a.tail*(b.tail+nb.reduce((v,x)=>v+x,0))+b.tail*na.reduce((v,x)=>v+x,0);
  for(let i=0;i<order;i++) for(let j=0;j<order;j++) {
    if(i+j>=order) tail+=na[i]*nb[j];
    else {
      const v=product(a.rows[i],b.rows[j]);
      v.forEach((x,k)=>{rows[i+j][k]+=x;});
    }
  }
  return {rows,tail};
}
function powers(c) {
  return [c[0],3*(c[1]-c[0]),3*((c[2]-c[1])-(c[1]-c[0])),(c[3]-c[2])-2*(c[2]-c[1])+(c[1]-c[0])];
}
function elevate(c) {
  if(c.length===4) return c;
  if(c.length===3) return [c[0],(c[0]+2*c[1])/3,(2*c[1]+c[2])/3,c[2]];
  if(c.length===2) return [c[0],(2*c[0]+c[1])/3,(c[0]+2*c[1])/3,c[1]];
  return Array(4).fill(c[0]);
}
function observedField(axis,pole,water,solid,h,dg) {
  const wa=water.gradient.map(row=>scale(row,h)),rb=solid.gradient.map(row=>scale(row,h));
  const {left,product}=relativePlaneRows(axis,wa,rb);
  const d=sub(solid.center,water.center),quad=scale(dg,.5*h*h),travel=plus(scale(sub(solid.velocity,water.velocity),h),quad,-2);
  const center=left.map((v,k)=>dot(v,d)+(k ? dot(left[k-1],travel)+
    (k>=2 ? dot(left[k-2],quad) : 0) : dot(axis,sub(water.center,pole))));
  const w=Math.hypot(...wa.flat()),both=w+Math.hypot(...rb.flat());
  const remainder=(x,k,f)=>length(axis)*Math.exp(x)*x**k/f;
  const centerTail=length(d)*remainder(w,9,362880)+length(travel)*remainder(w,8,40320)+length(quad)*remainder(w,7,5040);
  const radialTail=remainder(both,9,362880);
  return (a,b)=>{
    const r=sub(a,solid.center),s=sub(b,solid.center);
    return {rows:center.map((v,k)=>[v+dot(product[k],r),v+dot(product[k],s)]),
      tail:centerTail+Math.max(length(r),length(s))*radialTail};
  };
}

export function sweptChartSurface(geometry,water,solid,h,mean,relativeGravity,inspect=false,releaseScale=0) {
  const {s,face,edges,eps}=geometry,m=face.normal,dg=scale(relativeGravity,-1);
  const size=h*(Math.hypot(...water.gradient.flat())+Math.hypot(...solid.gradient.flat()));
  if(size>12) return {safe:false,deficit:Infinity};
  const d=powers(s.displacement.map(x=>dot(m,x)));
  const b=powers(s.velocity.map(x=>h*water.curveAmplitude*dot(m,sub(x,mean))));
  let deficit=0;
  const witnesses=[],curves=[];
  const planeField=observedField(m,face.points[0],water,solid,h,dg);
  const depthField=observedField(s.coordinate,s.origin,water,solid,h,dg);
  for(const [p,v] of edges) {
    const end=plus(p,v),plane=planeField(p,end),t=depthField(p,end);
    const square=multiply(t,t),cube=multiply(t,square),modes=[t,square,cube];
    const rows=plane.rows.map((r,k)=>elevate(r).map(z=>z-(k===0 ? d[0] : k===1 ? b[0] : 0)));
    let tail=plane.tail;
    for(let i=0;i<3;i++) {
      const mode=modes[i],a=d[i+1],z=b[i+1];
      tail+=Math.abs(a)*mode.tail+Math.abs(z)*(mode.tail+norm(mode.rows.at(-1)));
      for(let k=0;k<order;k++) {
        const r=elevate(mode.rows[k]);
        for(let j=0;j<4;j++) {
          rows[k][j]-=a*r[j];
          if(k+1<order) rows[k+1][j]-=z*r[j];
        }
      }
    }
    rows.push(Array(4).fill(-tail));
    if(inspect) curves.push(rows);
    const onMiss=inspect && ((u,correction)=>{
      const point=plus(p,v,u),depth=dot(s.coordinate,sub(point,s.origin));
      const x=sub(point,cubicAt(s.displacement,depth));
      if(edgePlanes(face).some(side=>signedDistance(side,x)>eps)) return;
      const grad=plus(m,s.coordinate,-dot(m,derivative(s.displacement,depth)));
      const size=length(grad);
      witnesses.push({point,normal:scale(grad,-1/size),gap:signedDistance(face,x)/size,correction:correction/size});
    });
    deficit=Math.max(deficit,traceDeficit(rows,h,eps,geometry.sites.length,onMiss));
  }
  return {safe:deficit===0,deficit,witnesses,release:deficit && inspect ? separatedFraction(curves,eps+releaseScale) : 0};
}
