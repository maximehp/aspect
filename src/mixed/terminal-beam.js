// Restrict the finite owners of a beam once. At parameter t a point differs
// from p+t*d by at most pr+t*dr. Each halfspace gives one necessary linear
// inequality in t. The oriented Pluecker edge test additionally bounds the
// actual intersection of the ray and the receiver plane.
import {along,cross,dot,minus,unit} from './region-geometry.js';
const norm=v=>Math.hypot(...v);
const eps=2e-12;
function restrict(range,h,g){
  if(g>0)range.lo=Math.max(range.lo,-h/g);else if(g<0)range.hi=Math.min(range.hi,-h/g);else if(h<0)range.hi=-1;
}
export function terminalBeam(shapes,p,d,pr,dr,excluded,limit,stats,contacts){
  const list=[];
  for(const physical of shapes){
    if(excluded.includes(physical))continue;
    const s=contacts?.get(physical)?.plane??physical;
    stats.switchProposals=(stats.switchProposals??0)+1;
    const it={lo:0,hi:limit};
    for(let k=0;k<3;k++){
      restrict(it,p[k]-s.lo[k]+pr+eps,d[k]+dr);
      restrict(it,s.hi[k]-p[k]+pr+eps,dr-d[k]);
    }
    if(it.hi<it.lo)continue;
    const item={s:physical,it,edges:[]};
    if(!s.r){
      const n=unit(s.n),den=dot(n,d),h=dot(n,minus(p,s.c));
      restrict(it,h+pr+eps,den+dr);restrict(it,pr-h+eps,dr-den);
      if(it.hi<it.lo)continue;
      // From a known side, every positive hit has the same crossing sign,
      // even when the open cone also contains parallel rays which miss.
      const sign=Math.abs(den)>dr+eps?Math.sign(den):Math.abs(h)>pr+eps?-Math.sign(h):0;
      item.side=sign?Number(sign>0):null;
      let full=true;
      for(let i=0;i<s.v.length;i++){
        const v=s.v[i],edge=minus(s.v[(i+1)%s.v.length],v),delta=minus(p,v);
        const inward=s.sides[i],sigma=norm(inward);
        restrict(it,dot(inward,delta)+pr*sigma+eps,dot(inward,d)+dr*sigma);
        if(it.hi<it.lo)break;
        // n dot d * inward dot (hit-v) is a bilinear expression in p,d.
        // Use the actual inward halfspace and its scale, independent of winding.
        const a=dot(inward,delta),b=dot(n,minus(p,s.c)),vdir=dot(inward,d);
        const gradD=along(n.map(x=>a*x),inward,-b);
        const gradP=along(inward.map(x=>den*x),n,-vdir);
        const value=sign*dot(gradD,d);
        const err=dr*norm(gradD)+pr*norm(gradP)+2*sigma*pr*dr+eps*(1+norm(edge)+Math.abs(a)+Math.abs(b));
        if(sign && value < -err){it.hi=-1;break;}
        if(!sign || value<=err){item.edges.push(i);full=false;}
      }
      if(it.hi<it.lo)continue;
      // If the entire bundle crosses this finite plane, it supplies a far
      // bound for every other owner. A mere positive possible hit cannot.
      if(full && Math.abs(den)>dr+eps && Math.abs(h)>pr+eps && den*h<0){
        const cap=(Math.abs(h)+pr+eps)/(Math.abs(den)-dr-eps);
        item.covers=true;limit=Math.min(limit,cap);
      }
    }
    list.push(item);
  }
  return {limit,list:list.filter(a=>a.it.lo<=limit).map(a=>({...a,it:{lo:a.it.lo,hi:Math.min(a.it.hi,limit)}}))};
}
