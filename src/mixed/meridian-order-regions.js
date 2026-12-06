import {cross,dot,minus} from './region-geometry.js';

// An exit ray that meets two finite donor edges is the intersection of
// their two planes through Q. It also lies in the meridian of the sphere.
// The three plane normals have zero determinant on the exchange curve.
// Its cubic term vanishes because the leading cross product is along Q.
export function meridianOrderRegions(sweeps,edgeFor,axis,ball,target,store,matches,combine,work){
  const pairs=new Map(),words=new Map();
  for(const sweep of sweeps){
    for(let k=1;k<sweep.bounds.length;k++){
      const a=edgeFor.get(sweep.bounds[k-1].test),b=edgeFor.get(sweep.bounds[k].test);
      if(!a || !b || a===b)continue;
      const x=a.id<b.id?a:b,y=a.id<b.id?b:a,key=x.id+'/'+y.id;
      if(!pairs.has(key))pairs.set(key,[x,y]);
    }
  }
  if(!pairs.size)return combine(sweeps);
  const n=target.n,drop=n.map(Math.abs).indexOf(Math.max(...n.map(Math.abs)));
  const i=(drop+1)%3,j=(drop+2)%3,o=sweeps[0].q;
  const scale=Math.max(...sweeps.map(s=>Math.max(Math.abs(s.q[i]-o[i]),Math.abs(s.q[j]-o[j]))));
  if(scale<1e-8)return combine(sweeps);
  function at(u,v){
    const q=[...o];q[i]+=u*scale;q[j]+=v*scale;q[drop]-=scale*(u*n[i]+v*n[j])/n[drop];return q;
  }
  const poses=[[0,0],[-1,0],[1,0],[0,-1],[0,1],[1,1]].map(([u,v])=>at(u,v));
  const features=[];
  for(const [a,b] of pairs.values()){
    const aDir=minus(a.b.q,a.a.q),bDir=minus(b.b.q,b.a.q);
    function determinant(q){
      const A=cross(aDir,minus(q,a.a.q)),B=cross(bDir,minus(q,b.a.q));
      return dot(cross(A,B),cross(axis,minus(q,ball.c)));
    }
    const values=sweeps.map(s=>determinant(s.q));
    if(Math.min(...values)>=0 || Math.max(...values)<=0)continue;
    const [c,l,r,bottom,top,diag]=poses.map(determinant),x=(r-l)*.5,y=(top-bottom)*.5;
    const xx=(r+l)*.5-c,yy=(top+bottom)*.5-c,xy=diag-c-x-y-xx-yy;
    const magnitude=Math.max(...[c,x,y,xx,yy,xy].map(Math.abs));
    if(!(magnitude>1e-14))continue;
    const signs=values.map(v=>Number(v>=0)),key=signs.join('');
    if(words.has(key))continue;
    const feature={signs,coeff:[c,x,y,xx,xy,yy].map(v=>v/magnitude)};
    words.set(key,feature);features.push(feature);
  }
  if(!features.length)return combine(sweeps);
  const candidates=[...new Set(sweeps.map(s=>s.root))];
  const losses=candidates.map(root=>sweeps.map(s=>{
    if(s.root===root)return 0;
    let wrong=0,total=0;
    for(const list of s.witnesses)for(const ray of list){total++;if(!matches(root,ray))wrong++;}
    return wrong/total;
  }));
  function best(ids){
    let error=Infinity,root;
    for(let i=0;i<candidates.length;i++){
      const e=ids.reduce((sum,j)=>sum+losses[i][j],0);
      if(e<error){root=candidates[i];error=e;}
    }
    return {root,error};
  }
  function build(ids){
    const baseline=best(ids);if(!baseline.error)return baseline.root;
    let loss=baseline.error,choice,parts;
    for(const f of features){
      const g=[[],[]];for(const k of ids)g[f.signs[k]].push(k);
      if(g.some(list=>!list.length))continue;
      const e=best(g[0]).error+best(g[1]).error;
      if(e<loss-1e-8){loss=e;choice=f;parts=g;}
    }
    if(!choice)return combine(ids.map(k=>sweeps[k]));
    const [a,b]=parts.map(build);if(a===b)return a;
    const [c,x,y,xx,xy,yy]=choice.coeff;
    const polynomial=store.intern([[o[i],o[j],1/scale,c],[x,y,xx,xy],[yy,0,0,0]]);
    work.meridianOrderRegions=(work.meridianOrderRegions??0)+1;
    return store.intern([[polynomial,i,j,35],[a,b,0,0]]);
  }
  work.dustPathReconstructions+=pairs.size;
  return build(sweeps.map((_,k)=>k));
}
