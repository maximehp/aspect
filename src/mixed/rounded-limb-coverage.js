// The grazing generator of a rounded edge separates two terminal drawings.
// In an unfolded sheet view it projects to a straight line. Keep both sides
// along that line so projection rounding can be resolved at the actual ray.
import {filmBounds,segmentLookup} from './film-segments.js';
import {along,cross,dot,minus,nearestSurface,plus,reflect,times,unit} from './region-geometry.js';

function generators(s,view,mirror,segments){
  const axes=s.v.slice(0,3),radius=-s.r,core=s.half.map(x=>x-radius);
  const local=axes.map(n=>dot(n,minus(view.p,s.c)));
  const dual=axes.map((n,k)=>{
    const v=cross(axes[(k+1)%3],axes[(k+2)%3]);return times(v,1/dot(n,v));
  });
  const film=p=>{
    const d=minus(p,view.p),z=dot(d,view.d);
    return z>1e-6?[dot(d,view.r)/dot(view.r,view.r)/z,dot(d,view.v)/dot(view.v,view.v)/z]:null;
  };
  for(let k=0;k<3;k++){
    const i=(k+1)%3,j=(k+2)%3;
    for(const si of [-1,1])for(const sj of [-1,1]){
      const a=local[i]-si*core[i],b=local[j]-sj*core[j],square=a*a+b*b;
      if(square<=radius*radius)continue;
      const bend=Math.sqrt(square-radius*radius);
      for(const side of [-1,1]){
        const u=(radius*a-side*b*bend)/square,v=(radius*b+side*a*bend)/square;
        if(u*si<=0 || v*sj<=0)continue;
        const c=along(along(s.c,dual[i],si*core[i]+radius*u),dual[j],sj*core[j]+radius*v);
        const p=film(along(c,dual[k],-core[k])),q=film(along(c,dual[k],core[k]));
        if(!p || !q)continue;
        const dx=q[0]-p[0],dy=q[1]-p[1],len=Math.hypot(dx,dy);
        if(len<1e-9)continue;
        const line=[-dy/len,dx/len,(dy*p[0]-dx*p[1])/len];
        const pad=4e-6*(1+Math.abs(line[2])),box=filmBounds([p,q]).map(([x,y])=>[x-pad,y+pad]);
        if(box.some(([lo,hi])=>lo>1||hi< -1))continue;
        segments.push({s,mirror,line,pad,box,mask:(1<<i)|(1<<j)});
      }
    }
  }
}

export function roundedLimbCoverage(shapes,basis,work){
  const shapesWithRim=shapes.filter(s=>s.r<0 && s.kind===0 && !s.contactLinks.length),segments=[];
  for(const mirror of [null,...shapes.filter(s=>!s.r && (s.kind===1 || s.kind===4))]){
    const view=mirror?{p:plus(mirror.c,reflect(minus(basis.p,mirror.c),mirror.n)),d:reflect(basis.d,mirror.n),
      r:reflect(basis.r,mirror.n),v:reflect(basis.v,mirror.n)}:basis;
    for(const s of shapesWithRim)generators(s,view,mirror,segments);
  }
  const lookup=segmentLookup(segments);
  function terminal(uv,mirror){
    let p=basis.p,d=unit(plus(along(basis.d,basis.r,uv[0]),times(basis.v,uv[1]))),owner=-1;
    const steps=[],visited=new Set();let reflected=false;
    for(;;){
      const h=nearestSurface(shapes,p,d,owner,work),s=shapes[h.id];
      if(!s || s.r || (s.kind!==1 && s.kind!==4)){
        if(owner>=0 && (!mirror || reflected) && s && s.kind===0 && !s.contactLinks.length)
          return {uv,p,d,h,route:steps.join('/')};
        return;
      }
      const turn=s===mirror && !reflected;
      if(!turn && s.kind!==4)return;
      const step=s.i+':'+Number(!turn);
      if(visited.has(step))return;
      visited.add(step);steps.push(step);
      work.glassPathReconstructions++;
      p=along(p,d,h.t);owner=s.i;
      if(turn){d=reflect(d,h.n);reflected=true;}
    }
  }
  return row=>{
    if(row.fixedOwner>=0 && ![1,4].includes(shapes[row.fixedOwner].kind))return;
    const candidates=lookup(filmBounds(row.poly)),guards=new Map();
    for(const e of candidates){
      const [x,y,c]=e.line,ds=row.poly.map(p=>x*p[0]+y*p[1]+c);
      if(Math.min(...ds)>e.pad || Math.max(...ds)<-e.pad)continue;
      const sites=[];
      for(let k=0;k<row.poly.length;k++){
        const p=row.poly[k],j=(k+1)%ds.length;
        if(Math.abs(ds[k])<=e.pad)sites.push(p);
        if(ds[k]*ds[j]<0)sites.push(along(p,minus(row.poly[j],p),ds[k]/(ds[k]-ds[j])));
      }
      if(!sites.length)continue;
      const m=times(sites.reduce(plus,[0,0]),1/sites.length),height=x*m[0]+y*m[1]+c;
      if(m.some((v,k)=>v<e.box[k][0]||v>e.box[k][1]))continue;
      const pair=[-1,1].map(side=>terminal(along(m,[x,y],side*2*e.pad-height),e.mirror));
      if(pair.some(h=>!h) || pair[0].route!==pair[1].route || pair[0].h.id===pair[1].h.id)continue;
      const front=pair.find(t=>t.h.id===e.s.i);
      if(!front || (front.h.face&7)!==e.mask || (front.h.face&2048)!==0)continue;
      const back=pair.find(t=>t!==front);
      if(front.h.t>=back.h.t)continue;
      const path=front.route;
      if(!guards.has(path))guards.set(path,[]);
      guards.get(path).push({front,back,line:[x,y,c,e.pad]});
    }
    return guards;
  };
}
