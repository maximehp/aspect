// A receiver section can contain several contour configurations where two
// clipped edges become coincident. Isolate the changing expression on the
// material itself. Each result is an ordinary region with a complete source
// and extinction program. No illumination samples are stored.
import {along,minus,plus,times} from './region-geometry.js';

export function refineSourceRegion(poly,world,sample,initial,branch,scale,work,options={}){
  const minimum=(options.depth?1e-7:.0005)*scale,center=p=>times(p.reduce(plus,[0,0]),1/p.length);
  function cut(p,line){
    const left=[],right=[];
    for(let j=0;j<p.length;j++){
      const a=p[j],b=p[(j+1)%p.length],x=line(a),y=line(b);
      if(x<=0)left.push(a);if(x>=0)right.push(a);
      if(x*y<0){const m=along(a,minus(b,a),x/(x-y));left.push(m);right.push(m);}
    }
    return [left,right];
  }
  function visit(p,c,depth,used){
    const middle=center(p),lo=[Infinity,Infinity],hi=[-Infinity,-Infinity];
    for(const v of p)for(let k=0;k<2;k++){lo[k]=Math.min(lo[k],v[k]);hi[k]=Math.max(hi[k],v[k]);}
    const width=hi[0]-lo[0],height=hi[1]-lo[1];
    if(Math.max(width,height)<minimum || Math.min(width,height)<1e-6*scale)return c.program;
    const sites=p.map(v=>along(v,minus(middle,v),.015));
    const end=depth>=(options.depth??3);
    if(end && !options.classify){
      const key=options.unresolved??'unresolvedMaterialCells';work[key]=(work[key]??0)+1;return c.program;
    }
    const answers=sites.map(v=>sample(world(v)));
    if(answers.every(a=>a.signature===c.signature))return c.program;
    if(options.classify){
      const branch=options.classify([c,...answers],()=>sites.map((v,k)=>
        sample(world(times(plus(v,sites[(k+1)%sites.length]),.5)))),
        options.cut?()=>sites.map(v=>sample(world(times(plus(v,middle),.5)))):undefined);
      if(branch!==undefined)return branch;
      if(end){
        const key=options.unresolved??'unresolvedMaterialCells';work[key]=(work[key]??0)+1;return c.program;
      }
    }
    if(options.cut){
      const boundary=options.cut(p,[c,...answers],options.rayAt,used);
      if(boundary){
        used.add(boundary.key);
        const [a,b]=boundary.pieces.map(q=>visit(q,sample(world(center(q))),depth+1,used));
        used.delete(boundary.key);
        return a===b?a:boundary.join(a,b);
      }
      if(end){
        const key=options.unresolved??'unresolvedMaterialCells';work[key]=(work[key]??0)+1;return c.program;
      }
    }
    const sides=new Map();
    for(const a of answers)sides.set(a.signature,1+(sides.get(a.signature)??0));
    const label=[...sides].sort((a,b)=>b[1]-a[1])[0][0],hits=[];
    for(let i=0;i<sites.length;i++){
      const j=(i+1)%sites.length,belongs=answers[i].signature===label;
      if(belongs===(answers[j].signature===label))continue;
      let a=sites[i],b=sites[j];
      for(let k=0;k<(options.steps??5);k++){
        const m=times(plus(a,b),.5);
        if((sample(world(m)).signature===label)===belongs)a=m;else b=m;
      }
      hits.push(times(plus(a,b),.5));
    }
    let u,v,h;
    if(hits.length===2){
      const [a,b]=hits,len=Math.hypot(...minus(a,b));
      if(len>1e-8*scale){u=(a[1]-b[1])/len;v=(b[0]-a[0])/len;h=-u*a[0]-v*a[1];}
    }
    if(h===undefined){u=Number(width>height);v=1-u;h=-u*middle[0]-v*middle[1];}
    const children=cut(p,q=>u*q[0]+v*q[1]+h);
    if(children.some(q=>q.length<3))return c.program;
    const splits=options.splits??'receiverApertureSplits';work[splits]=(work[splits]??0)+1;
    const [a,b]=children.map(q=>visit(q,sample(world(center(q))),depth+1,used));
    return a===b?a:branch({u,v,c:h},a,b);
  }
  return visit(poly,initial,0,options.cut?new Set():undefined);
}
