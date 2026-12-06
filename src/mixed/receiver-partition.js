// Partition a finite planar receiver at bounded scene-space incidence segments.
import {along,minus,plus,times} from './region-geometry.js';

export function partitionReceiver(s,events,initial,counter='receiverApertureSplits',retainInterior=false){
  const drop=s.n.map(Math.abs).indexOf(Math.max(...s.n.map(Math.abs))),x=(drop+1)%3,y=(drop+2)%3;
  const pos=(p)=>[p[x],p[y]],world=p=>{
    const q=[0,0,0];q[x]=p[0];q[y]=p[1];
    q[drop]=s.c[drop]-(s.n[x]*(q[x]-s.c[x])+s.n[y]*(q[y]-s.c[y]))/s.n[drop];return q;
  };
  const det=(a,b)=>a[0]*b[1]-a[1]*b[0],poly=initial??s.v.map(pos);
  if(poly.reduce((v,p,i)=>v+det(p,poly[(i+1)%poly.length]),0)<0)poly.reverse();
  const lines=[];
  for(const event of events){
    const [start,end]=event;
    const a=pos(start),b=pos(end),u=a[1]-b[1],v=b[0]-a[0],len=Math.hypot(u,v);
    if(len<1e-8)continue;
    lines.push({a,b,event,u:u/len,v:v/len,c:det(a,b)/len,lo:a.map((n,k)=>Math.min(n,b[k])),hi:a.map((n,k)=>Math.max(n,b[k]))});
  }
  const root={poly,lines},height=(e,p)=>e.u*p[0]+e.v*p[1]+e.c;
  function divide(node,work){
    const poly=node.poly,active=[],lo=[Infinity,Infinity],hi=[-Infinity,-Infinity];let best,score=0;
    for(const p of poly)for(let k=0;k<2;k++){lo[k]=Math.min(lo[k],p[k]);hi[k]=Math.max(hi[k],p[k]);}
    for(const e of node.lines){
      if(e.lo[0]>hi[0] || e.lo[1]>hi[1] || e.hi[0]<lo[0] || e.hi[1]<lo[1])continue;
      const ds=poly.map(p=>height(e,p)),d=Math.min(Math.max(...ds),-Math.min(...ds));
      if(d<2e-7)continue;
      const crosses=poly.every((p,i)=>{
        const dir=minus(poly[(i+1)%poly.length],p);return det(dir,minus(e.a,p))>=-1e-9 || det(dir,minus(e.b,p))>=-1e-9;
      });
      if(!crosses)continue;
      active.push(e);if(d>score){best=e;score=d;}
    }
    node.lines=null;
    if(!best){
      const c=times(poly.reduce(plus,[0,0]),1/poly.length);
      node.sites=[world(c),...poly.map(p=>world(along(p,minus(c,p),.005)))];return;
    }
    const left=[],right=[];
    for(let i=0;i<poly.length;i++){
      const a=poly[i],b=poly[(i+1)%poly.length],h=height(best,a),z=height(best,b);
      if(h<=0)left.push(a);if(h>=0)right.push(a);
      if(h*z<0){const q=along(a,minus(b,a),h/(h-z));left.push(q);right.push(q);}
    }
    work[counter]=(work[counter]??0)+1;
    if(retainInterior){
      node.interior=[left,right].map(p=>times(p.reduce(plus,[0,0]),1/p.length));
      const hs=poly.map(p=>height(best,p)),xs=poly.map(p=>best.v*(p[0]-best.a[0])-best.u*(p[1]-best.a[1]));
      node.interior.normal=[Math.min(...hs),Math.max(...hs)];
      node.interior.tangent=[Math.min(...xs),Math.max(...xs)];
    }
    node.edge=best;node.left={poly:left,lines:active};node.right={poly:right,lines:active};node.poly=null;
  }
  const locate=(p,work)=>{
    let node=root;const q=pos(p);
    while(true){
      if(node.lines)divide(node,work);
      if(!node.edge)return node;
      node=height(node.edge,q)<0?node.left:node.right;
    }
  };
  locate.prepare=(work,leaf,branch)=>{
    function visit(node){
      if(node.lines)divide(node,work);
      if(!node.edge)return leaf(node.sites,node.poly,world,x,y);
      const a=visit(node.left),b=visit(node.right);
      return a===b?a:branch(node.edge,x,y,a,b,node.interior);
    }
    return visit(root);
  };
  return locate;
}
