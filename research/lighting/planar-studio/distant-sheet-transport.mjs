// Project a finite planar donor over its own area when it subtends a small
// solid angle. Its full spatial modes participate in the same transfer matrix.
import {dot,sub} from '../../../src/cpu-geometry.js';
import {at} from '../../../src/angular-aperture.js';
import {gauss} from '../secret-validation/region-gauss.mjs';
import {terms} from './field.mjs';

export function distantSheetTransport(w,locate,order,only=null){
  const nodes=gauss(order);
  const donors=w.faces.map((face,id)=>{
    if(only!==null && id!==only)return null;
    const sites=[];
    for(const [u,wu] of nodes)for(const [v,wv] of nodes){
      const q=at(face,u,v);
      const sides=[1,-1].map(s=>{
        const n=face.normal.map(x=>s*x),hit=locate(id,q,n);
        if(!hit)return null;
        const [chart,x,y]=hit;
        return {off:chart.off,basis:terms(chart.degree,x,y)};
      });
      sites.push({q,sides,area:4*face.jacobian*wu*wv});
    }
    return {id,face,sites,radius:Math.max(...[1,-1].map(s=>Math.hypot(...face.axisU.map((x,k)=>x+s*face.axisV[k]))))};
  }).filter(Boolean);
  return (owner,p,n,count,acc)=>{
    const replaced=new Set();
    for(const {id,face,sites,radius} of donors){
      if(owner===id)continue;
      const d=sub(p,face.center),h=dot(face.normal,d),dist=Math.hypot(...d)-radius;
      if(!h || (only===null && (dist<radius || 4*face.jacobian*Math.abs(h)*count>=64*Math.PI*dist**3)))continue;
      replaced.add(id);
      const side=Number(h<0);
      for(const {q,sides,area} of sites){
        const mode=sides[side];if(!mode)continue;
        const ray=sub(q,p),cos=dot(n,ray);
        if(cos<=0||w.trace(p,ray,owner,true))continue;
        const r2=dot(ray,ray);
        const mass=count*area*cos*Math.abs(h)/(Math.PI*r2*r2);
        for(let j=0;j<mode.basis.length;j++){
          const col=mode.off+j;acc.set(col,(acc.get(col)??0)+mass*mode.basis[j]);
        }
      }
    }
    return replaced;
  };
}
