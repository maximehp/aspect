// A convex polyhedron's apparent contour changes when an eye crosses one of
// its supporting face planes. Derive the cyclic vertex addresses on either
// side of those events, independently of emitter and film subdivision.
const dot=(a,b)=>a.reduce((s,x,k)=>s+x*b[k],0);
export function contourProgram(body,points,lamp,axes,put,data,cache,stats){
  const {w,u,v,du,dv}=axes, side=Math.sign(lamp.c[w]-points[0][w]);
  if(!points.every(p=>body.vertices.every(q=>side*(q[w]-p[w])>.0002 && side*(lamp.c[w]-q[w])>.0002)))return -1;
  let fixed=0;
  const varying=[];
  for(const [i,f] of body.faces.entries()){
    const h=points.map(p=>dot(f.slice(0,3),p)-f[3]-1e-7);
    const e=2e-6*(1+Math.abs(f[3])+Math.max(...points.map(p=>p.reduce((s,x,k)=>s+Math.abs(x*f[k]),0))));
    if(Math.min(...h)>e)fixed|=1<<i;
    else if(Math.max(...h)>=-e)varying.push(i);
  }
  if(varying.length>5)return -1;
  const p=points[0].map((_,k)=>points.reduce((s,q)=>s+q[k]/points.length,0));
  const project=q=>[u,v].map((k,i)=>(p[k]-lamp.c[k]+(q[k]-p[k])*(lamp.c[w]-p[w])/(q[w]-p[w]))/(i?dv:du));
  const leaves=[];
  for(let mask=0;mask<2**varying.length;mask++){
    const flags=varying.reduce((s,f,i)=>s|(((mask>>i)&1)<<f),fixed);
    const adj=new Map(),pointsByName=new Map();
    function vertex(q,address,other){
      const id=q.join();if(!adj.has(id)){adj.set(id,[]);pointsByName.set(id,{q,address});}
      adj.get(id).push(other.join());
    }
    for(const e of body.edges){
      if(((flags>>>e.left)&1)===((flags>>>e.right)&1))continue;
      vertex(e.a,e.address,e.b);vertex(e.b,e.address+1,e.a);
    }
    if(adj.size<3||adj.size>60||[...adj.values()].some(a=>a.length!==2)){leaves.push(-1);continue;}
    const start=adj.keys().next().value;
    let q=start,old=null;
    const seq=[];
    do{seq.push(pointsByName.get(q));const a=adj.get(q);const next=a[0]===old?a[1]:a[0];old=q;q=next;}while(q!==start&&seq.length<adj.size);
    if(q!==start || seq.length!==adj.size){leaves.push(-1);continue;}
    // Orient the loop by the first emitting-coordinate edge's own support.
    // This remains valid if the witness lies outside the current face cell.
    const first=seq[0].q,second=seq[1].q;
    const same=(a,b)=>a.every((x,k)=>x===b[k]);
    const edge=body.edges.find(e=>same(e.a,first)&&same(e.b,second) || same(e.a,second)&&same(e.b,first));
    const h=(flags>>>edge.right&1)-(flags>>>edge.left&1);
    const handed=(axes.u===((axes.v+2)%3)?1:-1)*Math.sign(du*dv*(lamp.c[w]-p[w]));
    if((same(edge.a,first)?1:-1)*handed*h<0)seq.reverse();
    const addresses=seq.map(x=>x.address);
    const key=addresses.join();
    let root=cache.get(key);
    if(root===undefined){
      root=put(addresses.length,0,0,0);
      for(let j=0;j<addresses.length;j+=4)put(...Array.from({length:4},(_,k)=>addresses[j+k]??-1));
      cache.set(key,root);stats.contourCycles=(stats.contourCycles??0)+1;
    }
    leaves.push(root);
  }
  if(leaves.every(x=>x<0))return -1;
  const key='chart/'+body.faceStart+'/'+varying.join()+'/'+leaves.join();
  if(cache.has(key))return cache.get(key);
  const root=put(varying.length,0,0,0);
  for(let i=0;i<varying.length;i++)put(body.faceStart+varying[i],0,0,0);
  for(let j=0;j<leaves.length;j+=4)put(...Array.from({length:4},(_,k)=>leaves[j+k]??-1));
  cache.set(key,root);stats.contourRegions=(stats.contourRegions??0)+leaves.filter(x=>x>=0).length;
  return root;
}
export function contourShader(){
  return `var<private> contourPlane:array<vec3f,4>;
  fn preparedContour(at:i32,l:Light,p:vec3f,poly:ptr<function,Poly>)->bool{
    if(at<0 || (*poly).n!=4){return false;}let tests=i32(zones[at].x);var h=0;
    for(var i=0;i<tests;i++){let f=bank[i32(zones[at+1+i].x)];h|=i32(dot(f.xyz,p)>f.w+1e-7)<<u32(i);}
    let seq=i32(zones[at+1+tests+h/4][h%4]);if(seq<0){return false;}
    for(var j=0;j<4;j++){let a=(*poly).p[j];let d=(*poly).p[(j+1)%4]-a;contourPlane[j]=vec3f(-d.y,d.x,duv(d,-a));}(*poly).n=i32(zones[seq].x);let distance=dot(l.n,l.c-p);
    for(var i=0;i<(*poly).n;i++){let a=bank[i32(zones[seq+1+i/4][i%4])].xyz;
      let d=a-p;let q=p+d*(distance/dot(l.n,d))-l.c;
      (*poly).p[i]=vec2f(dot(q,l.u)/dot(l.u,l.u),dot(q,l.v)/dot(l.v,l.v));}
    return true;
  }`;
}
