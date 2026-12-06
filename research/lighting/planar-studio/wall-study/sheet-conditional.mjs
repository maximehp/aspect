// The cosine mass of each first-hit domain multiplies a nonnegative
// conditional radiance. The square of one analytic function is used on each
// domain. Both the camera and the feedback operator evaluate this expression.
import {screenFrame} from './screened-donor.mjs';import {firstHitMass} from './planar-partition.mjs';
function ramp(x){const t=Math.min(1,Math.max(0,x));return t*t*t*(10+t*(6*t-15));}
function gate(s,x,y){
 let dist=Math.max(0,Math.min(1-Math.abs(x),1-Math.abs(y)));
 function segment(a,b){const d=b[0]-a[0],e=b[1]-a[1],t=Math.min(1,Math.max(0,((x-a[0])*d+(y-a[1])*e)/(d*d+e*e||1)));dist=Math.min(dist,Math.hypot(x-a[0]-t*d,y-a[1]-t*e));}
 for(const [a,b]of s.segments)segment(a,b);
 for(const p of s.excluded){let interior=true;for(const [i,a]of p.entries()){const b=p[(i+1)%p.length];if((b[0]-a[0])*(y-a[1])-(b[1]-a[1])*(x-a[0])<0)interior=false;segment(a,b);}if(interior)return 0;}
 return ramp(dist/s.margin);
}
export function bindSheetConditional(P,w){
 if(!P.sheetConditionals?.length)return null;const by=new Map(),frames=w.faces.map(screenFrame);
 for(const s of P.sheetConditionals)by.set(s.owner*2+Number(s.sign<0),{s,f:w.faces[s.owner],frames:s.chosen.map(k=>frames[k])});
 return (c,u,v,old)=>{
  if(c.axes||c.dead)return old??1;const item=by.get(c.owner*2+Number(c.sign<0));if(!item)return old??1;
  const {s,f,frames}=item,[l,r,b,t]=c.bounds,x=(l+r+(r-l)*u)/2,y=(b+t+(t-b)*v)/2,g=gate(s,x,y);if(!g)return old??1;
  const p=f.center.map((v,k)=>v+x*f.axisU[k]+y*f.axisV[k]),M=firstHitMass(frames,p,s.n),mass=[0,0,0,M.at(-1)];for(let i=0;i<frames.length;i++)mass[i]=M[i];
  const z=[x,y,...mass.map(a=>1.6*Math.sqrt(Math.max(0,a)+1e-6))],K=[1,x,y,x*y,x*x,y*y,...z.slice(2)];let confidence=0,norm=0;
  for(const a of s.atoms){let r2=0;for(let i=0;i<6;i++)r2+=(z[i]-a.c[i])**2;const q=1/(1+r2*a.iw)**2;K.push(q);confidence+=q*a.trust;norm+=q;}
  const h=g*s.gain*confidence/Math.max(1e-20,norm);if(!old)return 1-h;
  const V=[0,0,0];for(let j=0;j<4;j++){if(!mass[j])continue;const col=[0,0,0],coef=s.coeff[j];for(let i=0;i<K.length;i++)for(let k=0;k<3;k++)col[k]+=K[i]*coef[3*i+k];
   for(let k=0;k<3;k++)V[k]+=mass[j]*col[k]*col[k];
  }return old.map((a,k)=>(1-h)*a+h*V[k]);
 };
}
