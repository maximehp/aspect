// A ray tube and the Euclidean offset of a box. The local distance to the
// inner box is quadratic between its six slab crossings. This is used only
// in preparation. A retained cylindrical or corner hit needs one named root.
import {along,dot,minus,roundedHit} from './region-geometry.js';
export function roundedTubeMiss(s,p,d,len,spread){
  const axes=s.v.slice(0,3),core=s.half.map(h=>h+s.r),o=axes.map(n=>dot(n,minus(p,s.c))),v=axes.map(n=>dot(n,d));
  const radius=-s.r+spread*Math.sqrt(axes.reduce((sum,n)=>sum+dot(n,n),0));
  const cuts=[0,len];
  for(let k=0;k<3;k++)if(v[k])for(const sign of [-1,1]){
    const t=(sign*core[k]-o[k])/v[k];if(t>0 && t<len)cuts.push(t);
  }
  cuts.sort((a,b)=>a-b);
  for(let j=1;j<cuts.length;j++){
    const a=cuts[j-1],b=cuts[j],mid=(a+b)/2;
    let A=0,B=0;
    for(let k=0;k<3;k++){
      const z=o[k]+mid*v[k];if(Math.abs(z)<=core[k])continue;
      A+=v[k]*v[k];B+=v[k]*(o[k]-Math.sign(z)*core[k]);
    }
    const t=A?Math.min(b,Math.max(a,-B/A)):a;
    const q=o.map((x,k)=>Math.max(0,Math.abs(x+t*v[k])-core[k]));
    if(dot(q,q)<=radius*radius)return false;
  }
  return true;
}
export function roundedBeamHit(s,p,d,pr,dr,limit){
  const h=roundedHit(s,p,d,limit);if(!h || dot(h.n,d)>=0)return;
  const t=h.t,axes=s.v.slice(0,3),core=s.half.map(h=>h+s.r),radius=-s.r;
  const o=axes.map(n=>dot(n,minus(p,s.c))),v=axes.map(n=>dot(n,d)),local=along(o,v,t);
  const signs=local.map((v,k)=>Math.abs(v)>core[k]?Math.sign(v):0);
  if(signs.filter(Boolean).length<2)return;
  const norm=Math.sqrt(axes.reduce((a,n,i)=>a+(signs[i]?dot(n,n):0),0));
  function projected(t){return Math.hypot(...signs.map((s,k)=>s?o[k]+t*v[k]-s*core[k]:0));}
  let te=2*(pr+t*dr+2e-12)*norm/Math.max(1e-10,-dot(h.n,d));
  for(;te<t;te*=2){
    const e=pr+(t+te)*dr+2e-12;
    if(signs.some((s,k)=>Math.abs(Math.abs(local[k])-core[k])<=Math.abs(v[k])*te+Math.hypot(...axes[k])*e))return;
    if(projected(t-te)<=radius+norm*e || projected(t+te)>=radius-norm*e)continue;
    return {t,te,at(p,d){
      let A=0,B=0,C=-radius*radius;
      for(let k=0;k<3;k++)if(signs[k]){
        const z=dot(axes[k],minus(p,s.c))-signs[k]*core[k],g=dot(axes[k],d);
        A+=g*g;B+=g*z;C+=z*z;
      }
      return C/(-B+Math.sqrt(B*B-A*C));
    }};
  }
}
