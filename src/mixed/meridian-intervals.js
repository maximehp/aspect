import {dot,minus} from './region-geometry.js';

// Intersect the *selector* with a fixed physical meridian, keeping both
// ends of every interval. An edge's supporting line can cross a sector
// even when its finite edge lies beyond this segment. A midpoint alone
// therefore cannot certify that a proposed selector serves the sector.
export function meridianIntervalCheck(q,C,r,e,tangent,dist,bank,incidence,rayAt,store){
  const zeros=new Map();
  function roots(id,i,j,mode){
    const key=[id,i,j,mode].join('/');if(zeros.has(key))return zeros.get(key);
    const out=[];
    if(mode===34)out.push(0);
    if(mode===1 && j<4){
      const x=incidence.side(id,i,j,q,e,0),y=incidence.side(id,i,j,q,tangent,0);
      if(y!==0)out.push(-dist*x*Math.sign(y)/Math.hypot(x,y));
    }else if(mode===1 && j===4){
      const n=bank.subarray(4*(id+1+i),4*(id+1+i)+3);
      const h=dot(n,minus(C,bank.subarray(4*id,4*id+3)))+Number(i===0);
      const a=dot(n,e),b=dot(n,tangent),s=a*a+b*b;
      if(s>1e-20 && h*h<r*r*s){
        const u=Math.sqrt(r*r*s-h*h)/s;
        for(const sign of [-1,1]){
          const x=-a*h/s-sign*b*u,y=-b*h/s+sign*a*u;
          if(x*(dist-x)-y*y<=0)continue;
          out.push(-dist*y/Math.hypot(dist-x,y));
        }
      }
    }
    zeros.set(key,out);return out;
  }
  function side(mode,id,i,j,path){
    if(mode===34)return path.impact;
    if(mode===35){
      const u=(q[i]-store.read(id,0))*store.read(id,2),v=(q[j]-store.read(id,1))*store.read(id,2);
      return store.read(id,3)+u*(store.read(id+1,0)+u*store.read(id+1,2)+v*store.read(id+1,3))+
        v*(store.read(id+1,1)+v*store.read(id+2,0));
    }
    return j===5?incidence.side(id,i,j,q,e,0):incidence.side(id,i,j,path.p,path.d,path.end);
  }
  return (root,bands)=>{
    const missed=[];
    function visit(at,lo,hi,program){
      if(at===program || hi-lo<1e-9*r)return;
      if(at<0){missed.push({...rayAt((lo+hi)/2),program});return;}
      const id=store.read(at,0),i=store.read(at,1),j=store.read(at,2),mode=store.read(at,3);
      const cuts=roots(id,i,j,mode).filter(x=>x>lo && x<hi).sort((a,b)=>a-b);
      let a=lo;
      for(const b of [...cuts,hi]){
        const path=rayAt((a+b)/2),s=side(mode,id,i,j,path);
        visit(store.read(at+1,Number(s>=0)),a,b,program);a=b;
      }
    }
    for(const {lo,hi,program} of bands)visit(root,lo,hi,program);
    return missed;
  };
}
