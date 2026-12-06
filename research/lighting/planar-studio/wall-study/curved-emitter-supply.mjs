// A native rounded silhouette cuts a finite polynomial emitter. The constant
// angular mass and its first direction are direct boundary expressions. The
// centroid projection and its quadratic remainder enclose emitted radiance.
import {dot,cross,unit,sub} from '../../../../src/cpu-geometry.js';
import {moments,screenFrame} from './screened-donor.mjs';
import {visiblePlanarDomains} from './planar-partition.mjs';
import {quadraticEmission} from './planar-gradient.mjs';
import {angularSolid,openAngularWindow} from './rounded-union.mjs';
const len=a=>Math.hypot(...a);
function evaluate(terms,x){
 const val=[0,0,0],grad=Array.from({length:3},()=>[0,0,0]),hess=Array.from({length:3},()=>Array(9).fill(0));
 for(const term of terms){
  const ids=term.powers.flatMap((n,k)=>Array(n).fill(k));if(ids.length>2)throw Error('Polynomial degree exceeds two');
  const q=ids.reduce((s,k)=>s*x[k],1);
  for(let k=0;k<3;k++){
   const v=term.rgb[k];val[k]+=v*q;
   if(ids.length===1)grad[k][ids[0]]+=v;
   if(ids.length===2){const [i,j]=ids;grad[k][i]+=v*x[j];grad[k][j]+=v*x[i];hess[k][i*3+j]+=v;hess[k][j*3+i]+=v;}
  }
 }return {val,grad,hess};
}
function enclosure(P,f,p,terms,mass,first){
 if(mass<1e-15)return {lo:[0,0,0],hi:[0,0,0],mid:[0,0,0]};
 const h=dot(P[0],f.normal),mean=first.map(x=>x/mass),z=dot(mean,f.normal),floor=Math.abs(h)/Math.max(...P.map(len));
 const m0=len(mean),projector=m0/Math.abs(z),varMass=mass*Math.max(0,1-m0*m0),d1=Math.abs(h)*projector/(floor*Math.abs(z))*varMass,d2=(h*projector/floor)**2*varMass;
 const x=mean.map((v,k)=>p[k]-f.center[k]+v*h/z),{val,grad,hess}=evaluate(terms,x);
 // Independent coordinate interval arithmetic encloses the exact polynomial
 // even for non-sign-definite individual terms and a skew material frame.
 const relative=P.map(q=>q.map((v,k)=>v+p[k]-f.center[k])),bounds=[0,1,2].map(k=>[Math.min(...relative.map(q=>q[k])),Math.max(...relative.map(q=>q[k]))]);
 const L=[0,0,0],H=[0,0,0];
 for(const term of terms){
  let interval=[1,1];for(const [i,d]of term.powers.entries())if(d){const [l,h]=bounds[i],f=d===2?[l*h<=0?0:Math.min(l*l,h*h),Math.max(l*l,h*h)]:[l,h];const a=interval.flatMap(x=>f.map(y=>x*y));interval=[Math.min(...a),Math.max(...a)];}
  for(let k=0;k<3;k++){const [l,h]=interval.map(x=>x*term.rgb[k]).sort((a,b)=>a-b);L[k]+=l;H[k]+=h;}
 }
 const lo=[],hi=[],mid=[];
 for(let k=0;k<3;k++){
  const b=len(grad[k])*d1+.5*len(hess[k])*d2,v=mass*val[k];lo.push(Math.max(mass*L[k],v-b));hi.push(Math.min(mass*H[k],v+b));mid.push(Math.max(lo[k],Math.min(hi[k],v)));
 }
 return {lo,hi,mid};
}
function emit(P,f,p,n,terms,solids,exact,full){
 if(!solids.length)return {lo:exact,hi:exact,mid:exact};
 const open=openAngularWindow(P,n,solids),m=Math.max(0,Math.min(full[0],open.mass)),v=open.first;
 if(m<2e-14)return {lo:[0,0,0],hi:[0,0,0],mid:[0,0,0]};
 if(full[0]-m<2e-14)return {lo:exact,hi:exact,mid:exact};
 const a=enclosure(P,f,p,terms,m,v),b=enclosure(P,f,p,terms,full[0]-m,full.slice(1,4).map((z,k)=>z-v[k]));
 const lo=a.lo.map((v,k)=>Math.max(v,exact[k]-b.hi[k])),hi=a.hi.map((v,k)=>Math.min(v,exact[k]-b.lo[k]));
 const mid=lo.map((v,k)=>Math.max(v,Math.min(hi[k],m<full[0]/2?a.mid[k]:exact[k]-b.mid[k])));return {lo,hi,mid};
}
export function prepareCurvedEmitter(room,geometry){
 const faces=geometry.faces,frames=faces.map((f,owner)=>({...screenFrame(f),owner}));
 const emission=faces.map((f,i)=>f.emission?.length?i:-1).filter(i=>i>=0);
 return (p,n,owner)=>{
  const planar=visiblePlanarDomains(frames,p,n,owner),curves=room.roundedBoxes.flatMap((s,j)=>j+faces.length===owner?[]:[angularSolid(s,p)]),rows=[];
  for(const i of emission){
   const f=faces[i],h=dot(sub(f.center,p),f.normal),out={i,lo:[0,0,0],hi:[0,0,0],mid:[0,0,0],ambiguous:0,parts:0};
   if(i!==owner&&Math.abs(h)>1e-12){
    const front=[],partial=[];
    for(const g of curves){
     const s=g.s,m=dot(sub(s.center,p),f.normal)*Math.sign(h),spread=s.radius+s.axes.reduce((v,a,j)=>v+Math.abs(dot(a,f.normal))*(s.halfSize[j]-s.radius),0);
     if(m+spread<=0||m-spread>=Math.abs(h))continue;
     if(m+spread<=Math.abs(h))front.push(g);else partial.push(g);
    }out.ambiguous=partial.length;
    for(const P of planar(i)){
     const full=moments(P,n,true);if(full[0]<1e-15)continue;const exact=quadraticEmission([P],f,p,n,f.emission),hi=emit(P,f,p,n,f.emission,front,exact,full),lo=partial.length?emit(P,f,p,n,f.emission,[...front,...partial],exact,full):hi;
     for(let k=0;k<3;k++){out.lo[k]+=lo.lo[k];out.hi[k]+=hi.hi[k];out.mid[k]+=.5*(lo.mid[k]+hi.mid[k]);}out.parts++;
    }
   }rows.push(out);
  }return rows;
 };
}
