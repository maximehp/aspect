// Two convex bodies A and B can occur in front-to-back order on one ray
// only from A + cone(A-B). Every n with max(n.A) <= min(n.B) supplies
// a halfspace n.P <= max(n.A) for that extrusion. The reverse order
// supplies n.P >= min(n.B). Restrict both convex sets to the receiver.
const dot=(a,b)=>a.reduce((s,v,k)=>s+v*b[k],0);
const sub=(a,b)=>a.map((v,k)=>v-b[k]);
const cross=(a,b)=>a.map((_,k)=>a[(k+1)%3]*b[(k+2)%3]-a[(k+2)%3]*b[(k+1)%3]);
const norm=a=>{const s=Math.hypot(...a);return s>1e-10?a.map(x=>x/s):null;};
const world=[[1,0,0],[0,1,0],[0,0,1]];
function supportBox(s){
  const axes=s.r<0?s.v.slice(0,3):world;
  const limits=axes.map(a=>{const v=s.vertices.map(p=>dot(sub(p,s.c),a));return [Math.min(...v)-.003,Math.max(...v)+.003];});
  const vertices=Array.from({length:8},(_,i)=>s.c.map((v,k)=>axes.reduce((sum,n,j)=>sum+n[k]*limits[j][(i>>j)&1],v)));
  const edges=vertices.flatMap((p,i)=>axes.flatMap((n,j)=>(i>>j)&1?[]:[{a:p,v:n}]));
  return {vertices,edges,axes};
}
function supportPlanes(a,b){
  const A=supportBox(a),B=supportBox(b);
  const axes=new Map();
  function test(v){
    let n=norm(v);if(!n)return;
    const k=n.findIndex(x=>Math.abs(x)>1e-8);
    if(n[k]<0)n=n.map(x=>-x);
    const key=n.map(x=>Math.round(x*1e7)).join();
    if(!axes.has(key))axes.set(key,n);
  }
  for(const n of [...A.axes,...B.axes])test(n);
  for(const [s,t]of [[A,B],[B,A]])for(const edge of s.edges)for(const q of t.vertices)test(cross(edge.v,sub(q,edge.a)));
  const rows=[];
  for(let n of axes.values()){
    const av=A.vertices.map(p=>dot(p,n)),bv=B.vertices.map(p=>dot(p,n));
    let h=Math.max(...av),l=Math.min(...bv);
    if(h>l+1e-8){
      h=-Math.min(...av);l=-Math.max(...bv);if(h>l+1e-8)continue;
      n=n.map(x=>-x);
    }
    rows.push({n,h,l});
  }
  return rows;
}
const at=(a,p)=>a[2]+a[0]*p[0]+a[1]*p[1];
function clip(poly,line){
  const out=[];
  for(let i=0;i<poly.length;i++){
    const a=poly[i],b=poly[(i+1)%poly.length],x=at(line,a),y=at(line,b);
    if(x>=0)out.push(a);
    if(x*y<0)out.push(a.map((v,k)=>v+(b[k]-v)*x/(x-y)));
  }
  return out;
}
export function receiverOverlapTable(shapes,ids,points,lamp,axes3,put,data,cache,stats) {
  const ranges=world.map((_,k)=>{const v=points.map(p=>p[k]);return [Math.min(...v),Math.max(...v)];});
  const normal=ranges.reduce((k,b,i)=>b[1]-b[0]<ranges[k][1]-ranges[k][0]?i:k,0);
  if(ranges[normal][1]-ranges[normal][0]>.001)return -1;
  const u=(normal+1)%3,v=(normal+2)%3,w=axes3.w,side=Math.sign(lamp.c[w]-points[0][w]);
  const before=s=>points.every(p=>side*(s.lo[w]-p[w])>.01 && side*(s.hi[w]-p[w])>.01);
  const cell=[[0,0],[1,0],[1,1],[0,1]].map(([a,b])=>[ranges[u][a],ranges[v][b]]);
  const mode=Array(shapes.length*shapes.length).fill(-1);
  function section(rows,reverse){
    let poly=cell;
    const lines=[];
    for(const {n,h,l} of rows){
      const t=reverse?1:-1,b=reverse?l:h;
      const line=[t*n[u],t*n[v],Math.max(...ranges[normal].map(z=>t*(n[normal]*z-b)))+.0002];
      if(cell.every(q=>at(line,q)>.000001))continue;
      poly=clip(poly,line);stats.pairSectionClips=(stats.pairSectionClips??0)+1;
      if(!poly.length)return -2;
      lines.push(line);
    }
    if(!lines.length)return -1;
    const boundary=lines.filter(f=>poly.some(q=>at(f,q)<.000002));
    if(!boundary.length)return -1;
    const key='p/'+u+'/'+boundary.join();
    if(cache.has(key))return cache.get(key);
    const root=put(boundary.length,u,v,0);
    for(const l of boundary)put(...l,0);
    cache.set(key,root);return root;
  }
  for(const [k,i] of ids.entries())for(const j of ids.slice(k+1)){
    const a=shapes[i],b=shapes[j];
    if(!before(a)||!before(b))continue;
    const key='b/'+i+'/'+j;
    if(!cache.has(key))cache.set(key,supportPlanes(a,b));
    const rows=cache.get(key);
    const x=section(rows,false);if(x===-1)continue;
    const y=section(rows,true);if(y===-1)continue;
    let root=-2;
    if(x!==-2 || y!==-2){
      const pair='s/'+x+'/'+y;
      if(!cache.has(pair))cache.set(pair,put(x,y,0,0));
      root=cache.get(pair);stats.variablePairRegions=(stats.variablePairRegions??0)+1;
    }else stats.separatedPairs=(stats.separatedPairs??0)+1;
    mode[i*shapes.length+j]=mode[j*shapes.length+i]=root;
  }
  if(mode.every(n=>n===-1))return -1;
  const key='m/'+mode.join();
  if(cache.has(key))return cache.get(key);
  const start=data.length/4;
  for(let i=0;i<mode.length;i+=4)put(...[0,1,2,3].map(k=>mode[i+k]??-1));
  cache.set(key,start);return start;
}
export function overlapSectionShader(shapes){
  return `
    var<private> overlapReceiver:vec3f;
    fn inReceiverSection(root:i32)->bool{
      if(root<0){return false;}let h=vec3i(zones[root].xyz);
      let q=vec3f(overlapReceiver[h.y],overlapReceiver[h.z],1);
      for(var k=0;k<h.x;k++){let l=zones[root+1+k].xyz;if(dot(q,l)< -.00001){return false;}}
      return true;
    }
    fn separateSections(a:i32,b:i32)->bool{
      if(polygonRefs<0){return false;}let root=i32(zones[polygonRefs-1].w);if(root<0){return false;}
      let i=a*${shapes}+b;let index=i32(zones[root+i/4][i%4]);if(index== -2){return true;}
      if(index<0){return false;}let s=vec2i(zones[index].xy);
      return !inReceiverSection(s.x) && !inReceiverSection(s.y);
    }`;
}
