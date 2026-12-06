// Smooth partition of unity over local polynomial continuations. A physical
// receiver has one shared radiance. The same weights enter all donor moments.
const clip=(s,a,b)=>Math.max(a,Math.min(b,s));
const cell=(x)=>clip(Math.floor((x+1)*8),0,15);
function basis(p,x) {const a=[1];if(p)a.push(x);for(let j=2;j<=p;j++)a.push(2*x*a[j-1]-a[j-2]);return a;}
function quintic(x){if(x<=0)return 1;if(x>=1)return 0;return (1-x)**3*(1+3*x+6*x*x);}
export function overlapSpace(P,groups,fraction){
 const charts=P.charts.map(c=>({...c})),at=new Map(charts.filter(c=>!c.dead).map(c=>[c.off,c])),patches=[];
 for(const {cs,owner,sign} of groups)for(const c of cs){
  const bounds=c.bounds,w=[];
  for(let k=0;k<4;k++){
   const axis=k>>1,other=2*(1-axis),there=k^1;
   let width=bounds[2*axis+1]-bounds[2*axis];
   for(const g of cs)if(g!==c&&Math.abs(g.bounds[there]-bounds[k])<1e-11&&Math.min(g.bounds[other+1],bounds[other+1])>=Math.max(g.bounds[other],bounds[other])-1e-11)
    width=Math.min(width,g.bounds[2*axis+1]-g.bounds[2*axis]);
   w.push(fraction*width);
  }
  at.get(c.off).overlapId=patches.length;patches.push({bounds,w,owner,sign});
 }
 return {...P,charts,overlapPatches:patches};
}
export function bindOverlaps(P){
 if(!P.overlapPatches?.length)return null;
 const scales=new Map((P.overlapScales??[]).map(s=>[2*s.owner+Number(s.sign<0),s]));
 const poles=new Map((P.jointContinuationRadii??[]).map(g=>[2*g.owner+Number(g.sign<0),g]));
 const maps=new Map(),patches=P.overlapPatches.map(g=>({...g,parts:[]}));
 for(const c of P.charts)if(c.overlapId!=null)patches[c.overlapId].parts.push(c);
 for(const g of patches){
  const id=2*g.owner+Number(g.sign<0);if(!maps.has(id))maps.set(id,Array.from({length:256},()=>[]));
  const bins=maps.get(id),[l,r,b,t]=g.bounds,[a,h,d,e]=g.w;
  for(let i=cell(l-a);i<=cell(r+h);i++)for(let j=cell(b-d);j<=cell(t+e);j++)bins[16*i+j].push(g);
 }
 return function overlap(c,u,v){
  if(c.overlapId==null)return null;
  const [l,r,b,t]=c.bounds,x=(l+r+u*(r-l))/2,y=(b+t+v*(t-b))/2;
  const key=2*c.owner+Number(c.sign<0),scale=scales.get(key);let width;
  if(scale){
    const d=scale.rows.map(a=>Math.max(0,Math.abs(a[0]+a[1]*x+a[2]*y)-a[3]));
    const h=scale.h*Math.hypot(1,...d)/Math.sqrt(31);width=scale.norm.map(v=>v*h);
  }
  const singular=poles.get(key);
  if(singular){
   const limits=width??[Infinity,Infinity];
   for(const q of singular.strokes){
    const t=q.t[0]+x*q.t[1]+y*q.t[2],h=q.h[0]+x*q.h[1]+y*q.h[2];
    const distance=Math.hypot(t,h),sloped=Math.hypot(t-q.shift*h,q.spread*h);
    for(let k=0;k<2;k++)limits[k]=Math.min(limits[k],Math.max(1e-14,singular.fraction*Math.min(distance*q.scale0[k],sloped*q.scale1[k])));
   }
   width=limits;
  }
  let sum=0;const items=[];
  for(const g of maps.get(2*c.owner+Number(c.sign<0))[16*cell(x)+cell(y)]){
   const [L,R,B,T]=g.bounds,w=width?g.w.map((z,k)=>z/(1+(z/width[k>>1])**4)**.25):g.w;
   const z=quintic(Math.max((L-x)/w[0],(x-R)/w[1]))*quintic(Math.max((B-y)/w[2],(y-T)/w[3]));
   if(!z)continue;
   const xx=clip(x,L,R),yy=clip(y,B,T),p=g.parts.length===1?g.parts[0]:g.parts.find(p=>xx>=p.bounds[0]-1e-12&&xx<=p.bounds[1]+1e-12&&yy>=p.bounds[2]-1e-12&&yy<=p.bounds[3]+1e-12);
   if(!p)throw Error('Missing restricted polynomial in overlap');
   const [a,b,d,e]=p.bounds;items.push([p,basis(p.degree,(2*x-a-b)/(b-a)),basis(p.degree,(2*y-d-e)/(e-d)),z]);sum+=z;
  }
  if(items.length===1&&items[0][0]===c)return null;
  for(const item of items)item[3]/=sum;
  if(!items.length)throw Error('Uncovered optical support');
  return items;
 };
}
