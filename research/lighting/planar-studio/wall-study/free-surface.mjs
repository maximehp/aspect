// A smooth replacement acts only on the free equilibrium polynomial.
// Every source, optical boundary term and previously prescribed physical
// channel still passes through the same continuous radiance evaluator.
import {smoothBox} from './compact-quadratic.mjs';
function ramp(x){if(x<=0)return 0;if(x>=1)return 1;return x*x*x*(10+x*(6*x-15));}
function support(s,x,y){
 let out=ramp((1-x)/s.margin)*ramp((1+x)/s.margin)*ramp((1-y)/s.margin)*ramp((1+y)/s.margin);
 if(!out)return 0;
 function line(a,b){const dx=b[0]-a[0],dy=b[1]-a[1],t=Math.min(1,Math.max(0,((x-a[0])*dx+(y-a[1])*dy)/(dx*dx+dy*dy||1)));out*=ramp(Math.hypot(x-a[0]-t*dx,y-a[1]-t*dy)/s.margin);}
 for(const [a,b] of s.segments)line(a,b);
 for(const poly of s.excluded){let inside=true;for(const [j,a]of poly.entries()){const b=poly[(j+1)%poly.length];inside&&=(b[0]-a[0])*(y-a[1])-(b[1]-a[1])*(x-a[0])>=0;line(a,b);}if(inside)return 0;}
 return out;
}
export function bindFreeSurface(P){
 if(!P.freeSurfaces?.length)return null;
 const by=new Map(P.freeSurfaces.map(s=>[2*s.owner+Number(s.sign<0),s])),bins=new Map();
 const cell=x=>Math.max(0,Math.min(23,Math.floor((1+x)*12)));
 for(const s of P.freeSurfaces)if(s.projections){
  const groups=Array.from({length:576},()=>[]);
  for(const a of s.projections)for(let i=cell(a.x-a.sx);i<=cell(a.x+a.sx);i++)for(let j=cell(a.y-a.sy);j<=cell(a.y+a.sy);j++)groups[24*i+j].push(a);
  bins.set(s,groups);
 }
 return (c,u,v,old)=>{
  if(c.axes||c.dead)return old??1;const s=by.get(2*c.owner+Number(c.sign<0));if(!s)return old??1;
  const [l,r,b,t]=c.bounds,x=(l+r+(r-l)*u)/2,y=(b+t+(t-b)*v)/2;
  if(s.projections){
   let gain=0;const q=[0,0,0];
   for(const a of bins.get(s)[24*cell(x)+cell(y)]){
    const u=(x-a.x)/a.sx,v=(y-a.y)/a.sy;if(Math.max(Math.abs(u),Math.abs(v))>=1)continue;
    const w=3*a.gain*smoothBox(2*u,2*v);gain+=w;
    if(!old||!w)continue;
    const X=[1,u,v,u*u,u*v,v*v];for(let j=0;j<X.length;j++)for(let k=0;k<3;k++)q[k]+=w*X[j]*a.coeff[3*j+k];
   }
   if(s.normalized)return old?old.map((v,k)=>(v+q[k])/(1+gain)):1/(1+gain);
   return old?old.map((a,k)=>a*(1-gain)+q[k]):1-gain;
  }
  const g=s.gain*support(s,x,y);
  if(!old)return 1-g;if(!g)return old;
  const X=[1,x,y,x*y,x*x,y*y];for(const [a,b,m,p,q]of s.atoms){
   const dx=x-a,dy=y-b;X.push(1/(1+Math.max(0,m*dx*dx+2*p*dx*dy+q*dy*dy))**2);
  }const value=[0,0,0];for(let j=0;j<X.length;j++)for(let k=0;k<3;k++)value[k]+=X[j]*s.coeff[3*j+k];
  return value.map((v,k)=>old[k]+g*(v-old[k]));
 };
}
