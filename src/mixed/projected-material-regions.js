// Pull an installed material-zone BSP back onto the receiver's continuous
// camera chart. Multiplying its material coordinate by the known signed
// depth denominator gives a linear film equation. Identical leaf equations
// share a node, including contiguous cells of complete shadow or clear light.
import {dot,minus,along} from './region-geometry.js';
export function materialRegionOverlay(zones,paths,work,include){
  const roots=new Map(),intern=new Map(),nodes=[];
  function tree(index){
    if(index<0)return -1;if(roots.has(index))return roots.get(index);
    const i=4*index;
    if(zones[i+3]>=0){
      const left=tree(zones[i+4]),right=tree(zones[i+3]);
      if(left===right){roots.set(index,left);return left;}
      const node=nodes.push({line:[zones[i],zones[i+1],zones[i+2]],left,right})-1;
      roots.set(index,node);return node;
    }
    const mode=zones[i];let key=''+mode;
    if(mode>1)key+='/'+[zones[i+1],zones[i+2],zones[i+4],zones[i+5]].join('/');
    if(!intern.has(key))intern.set(key,~(intern.size+1));const id=intern.get(key);
    roots.set(index,id);return id;
  }
  function overlay(s,view,regions){
    if(!zones || s.nd!==1)return regions;
    const height=dot(s.n,minus(s.c,view.p)),sign=Math.sign(height);
    for(let j=0;j<paths.length;j++){
      if(include && !include(s,paths[j]))continue;
      const i=4*(s.i*paths.length+j),root=tree(zones[i]);if(root<0)continue;
      const x=zones[i+1]%4,y=zones[i+2],next=[];
      function visit(node,poly){
        if(node<0){next.push(poly);return;}
        const {line,left,right}=nodes[node],a=line[0],b=line[1],c=line[2]+a*view.p[x]+b*view.p[y];
        const f=d=>sign*(c*dot(s.n,d)+height*(a*d[x]+b*d[y]));
        const u=f(view.r),v=f(view.v),w=f(view.d),ds=poly.map(p=>u*p[0]+v*p[1]+w);
        if(Math.max(...ds)<=0){visit(left,poly);return;}
        if(Math.min(...ds)>=0){visit(right,poly);return;}
        const neg=[],pos=[];
        for(let k=0;k<poly.length;k++){
          const l=(k+1)%poly.length,p=poly[k],q=poly[l],a=ds[k],b=ds[l];
          if(a<=0)neg.push(p);if(a>=0)pos.push(p);
          if(a*b<0){const c=along(p,minus(q,p),a/(a-b));neg.push(c);pos.push(c);}
        }
        work.materialRegionSplits++;if(neg.length>=3)visit(left,neg);if(pos.length>=3)visit(right,pos);
      }
      for(const p of regions)visit(root,p);
      regions=next;
    }
    return regions;
  }
  overlay.segments=s=>{
    const result=[];
    if(!zones || s.nd!==1)return result;
    for(let j=0;j<paths.length;j++){
      if(include && !include(s,paths[j]))continue;
      const i=4*(s.i*paths.length+j),root=tree(zones[i]);if(root<0)continue;
      const x=zones[i+1]%4,y=zones[i+2];
      function visit(node,poly){
        if(node<0)return;const {line,left,right}=nodes[node];
        const ds=poly.map(p=>line[0]*p[x]+line[1]*p[y]+line[2]);
        if(Math.max(...ds)<=0){visit(left,poly);return;}if(Math.min(...ds)>=0){visit(right,poly);return;}
        const neg=[],pos=[],crossings=[];
        for(let k=0;k<poly.length;k++){
          const m=(k+1)%poly.length,p=poly[k],q=poly[m],a=ds[k],b=ds[m];
          if(a<=0)neg.push(p);if(a>=0)pos.push(p);if(a===0)crossings.push(p);
          if(a*b<0){const h=along(p,minus(q,p),a/(a-b));neg.push(h);pos.push(h);crossings.push(h);}
        }
        work.materialRegionSplits++;
        if(crossings.length>=2)result.push([crossings[0],crossings[1],2]);
        if(neg.length>=3)visit(left,neg);if(pos.length>=3)visit(right,pos);
      }
      visit(root,s.v);
    }
    return result;
  };
  return overlay;
}
