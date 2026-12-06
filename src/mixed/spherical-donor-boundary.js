// Boundary of a convex donor face outside a spherical medium. Straight
// portions come from donor edges. The remaining boundary is circular where
// the dielectric displaces dust inside the face.
import {plus,minus,times,along,cross,dot,unit} from './region-geometry.js';
export function exteriorFaceEdges(poly,s,emit,arc){
  if(poly.length<3)return;
  const normal=unit(cross(minus(poly[1],poly[0]),minus(poly[2],poly[0])));
  const distance=dot(normal,minus(s.c,poly[0])),radius2=s.r*s.r-distance*distance;
  if(radius2<=0){if(emit)for(let j=0;j<poly.length;j++)emit(poly[j],poly[(j+1)%poly.length]);return;}
  const c=along(s.c,normal,-distance),r=Math.sqrt(radius2);
  const u=unit(cross(Math.abs(normal[1])<.8?[0,1,0]:[1,0,0],normal)),v=cross(normal,u),angles=[0,2*Math.PI];
  const circle=t=>plus(along(c,u,r*Math.cos(t)),times(v,r*Math.sin(t)));
  for(let j=0;j<poly.length;j++){
    const a=poly[j],b=poly[(j+1)%poly.length],d=minus(b,a),q=minus(a,s.c),A=dot(d,d),B=dot(q,d);
    if(A<=1e-20)continue;
    const disc=B*B-A*(dot(q,q)-s.r*s.r),cuts=[0,1];
    if(disc>0)for(const sign of [-1,1]){
      const t=(-B+sign*Math.sqrt(disc))/A;if(t<0||t>1)continue;cuts.push(t);
      const at=minus(along(a,d,t),c),angle=Math.atan2(dot(at,v),dot(at,u));angles.push(angle<0?angle+2*Math.PI:angle);
    }
    cuts.sort((x,y)=>x-y);
    for(let i=1;i<cuts.length;i++){
      const lo=cuts[i-1],hi=cuts[i],mid=along(q,d,(lo+hi)/2);
      if(emit && hi>lo && dot(mid,mid)>=s.r*s.r)emit(along(a,d,lo),along(a,d,hi));
    }
  }
  angles.sort((a,b)=>a-b);
  for(let i=1;i<angles.length;i++){
    const a=angles[i-1],b=angles[i];if(b-a<1e-10)continue;
    const m=circle((a+b)/2);
    if(poly.some((p,k)=>dot(cross(minus(poly[(k+1)%poly.length],p),minus(m,p)),normal)<-1e-9))continue;
    if(arc){arc(circle,a,b);continue;}
    const n=Math.ceil((b-a)/(2*Math.acos(1-.0002)));
    let prior=circle(a);
    for(let j=1;j<=n;j++){const next=circle(a+(b-a)*j/n);emit(prior,next);prior=next;}
  }
}
