// A ray from a source corner crosses a named edge of a gate on a plane
// through that corner and the two ends of the edge. The sixteen planes
// partition receiver space for an arbitrarily oriented quadrilateral source.
import { affineSupport, rectangleSupports, supportedClip } from './silhouette-support.js';
import { clipInstruction } from './portal-polygons.js';

const dot = (a,b) => a.reduce((sum,v,k)=>sum+v*b[k],0);
const sub = (a,b) => a.map((v,k)=>v-b[k]);
const cross = (a,b) => a.map((_,k)=>a[(k+1)%3]*b[(k+2)%3]-a[(k+2)%3]*b[(k+1)%3]);
const extent = values => [Math.min(...values),Math.max(...values)];
const value = (plane,p) => dot(plane.slice(0,3),p)+plane[3];

// Edges of a convex polytope are intersections of two of its supporting
// planes. Preserve that incidence when clipping the three-dimensional cells.
function boxVertices(lo,hi) {
  return Array.from({length:8},(_,i)=>({
    q:lo.map((v,k)=>(i>>k)&1 ? hi[k] : v),
    sides:lo.map((_,k)=>2*k+((i>>k)&1))
  }));
}
function restrict(vertices,plane,side,boundary) {
  const distances=vertices.map(v=>side*value(plane,v.q));
  const keep=vertices.filter((_,i)=>distances[i]>=0);
  for(let i=0;i<vertices.length;i++)for(let j=0;j<i;j++){
    if(distances[i]*distances[j]>=0)continue;
    const a=vertices[i],b=vertices[j],edge=a.sides.filter(k=>b.sides.includes(k));
    if(edge.length<2)continue;
    const t=distances[i]/(distances[i]-distances[j]);
    keep.push({q:a.q.map((x,k)=>x+(b.q[k]-x)*t),sides:[...edge,boundary]});
  }
  return keep;
}
export function compileGateSupport(lamp,gate,shapes,put,data,stats,levels=14) {
  const u=sub(lamp.v[1],lamp.v[0]).map(x=>.5*Math.fround(x));
  const v=sub(lamp.v[3],lamp.v[0]).map(x=>.5*Math.fround(x));
  const corners=[[-1,-1],[1,-1],[1,1],[-1,1]].map(([a,b])=>lamp.c.map((x,k)=>x+a*u[k]+b*v[k]));
  const side=Math.sign(dot(gate.n,sub(lamp.c,gate.c)));
  const near=corners.map(p=>side*dot(gate.n,sub(p,gate.c)));
  const guardDepth=8e-6*(1+Math.hypot(...sub(lamp.c,gate.c))+Math.hypot(...u)+Math.hypot(...v));
  if(!side||Math.min(...near)<Math.max(.0005,guardDepth))return -1;
  const receivers=shapes.filter(s=>!s.emissive);
  if(!receivers.length)return -1;
  const lo=lamp.c.map((_,k)=>Math.fround(Math.min(...receivers.map(s=>s.lo[k]))-.001));
  const hi=lamp.c.map((_,k)=>Math.fround(Math.max(...receivers.map(s=>s.hi[k]))+.001));
  const points=boxVertices(lo,hi),edges=gate.v.map((a,i)=>{
    const b=gate.v[(i+1)%4],edge=sub(b,a);
    const magnitude=points.map(({q})=>Math.hypot(...sub(a,q))*Math.hypot(...sub(b,q))*
      (Math.hypot(...sub(lamp.c,q))+Math.hypot(...u)+Math.hypot(...v)));
    return corners.map(q=>{
      const n=cross(edge,sub(q,a)).map(x=>-side*x);
      const len=Math.hypot(...n);if(len<1e-8)return null;
      const normal=n.map(x=>x/len);
      const plane=[...normal,-dot(normal,a)].map(Math.fround);
      const scale=1+Math.max(...lo.map(Math.abs),...hi.map(Math.abs));
      return {plane,guard:1.5e-5*scale+6e-6*(1+Math.max(...magnitude))/len};
    });
  });
  if(edges.flat().some(f=>!f))return -1;
  // In a terminal receiver cell the four source corners already have
  // certified sides. Track the two support lines of each new corner so that
  // later pane edges can have fixed operands as well. The range must allow
  // the rounding of every preceding interpolation.
  const unitSquare=[[-1,-1],[1,-1],[1,1],[-1,1]];
  function crossingProgram(poly,masks){
    const program=[-3,-3,-3,-3];
    if(masks.includes(0)||masks.every(m=>m===15))return program;
    const bounds=[0,1,2].map(k=>extent(poly.map(p=>p.q[k])));
    const box=boxVertices(bounds.map(x=>x[0]),bounds.map(x=>x[1]));
    let vertices=rectangleSupports(unitSquare.map(p=>p.map(x=>[x,x])));
    for(const [j,a] of gate.v.entries()){
      if(masks[j]===15){program[j]=-1;continue;}
      const b=gate.v[(j+1)%4];
      const l=box.map(({q})=>{
        const n=cross(sub(a,q),sub(b,q)).map(x=>side*x);
        return [dot(n,u),dot(n,v),dot(n,sub(lamp.c,q))];
      });
      const broad=Math.max(...box.map(({q})=>
        Math.hypot(...sub(a,q))*Math.hypot(...sub(b,q))*
        (Math.hypot(...sub(lamp.c,q))+Math.hypot(...u)+Math.hypot(...v))));
      const error=8e-6*(1+broad);
      const line=[0,1,2].map(k=>{const [a,b]=extent(l.map(x=>x[k]));return [a-error,b+error];});
      line.support=affineSupport(l,3*error);
      const clipped=supportedClip(clipInstruction,vertices,line);
      if(!clipped)break;
      if(!clipped.vertices.length){program[j]=-2;break;}
      program[j]=clipped.inside?clipped.inside.reduce((bits,x,i)=>bits+(Number(x)<<i),0):-1;
      vertices=clipped.vertices;
    }
    return program;
  }
  const leaves=new Map(),nodes=new Map();
  function leaf(masks,poly){
    const program=crossingProgram(poly,masks);
    const key=[masks,program].join('/');if(leaves.has(key))return leaves.get(key);
    const at=put(...masks);put(0,0,0,-1);put(...program);leaves.set(key,at);
    if(program.every(x=>x!==-3))stats.completeGatePrograms=(stats.completeGatePrograms??0)+1;return at;
  }
  function visit(poly,used,depth) {
    let split=null;
    const masks=edges.map(faces=>{
      let mask=0,known=true;
      for(const [i,{plane,guard}]of faces.entries()){
        const [a,b]=extent(poly.map(p=>value(plane,p.q)));
        if(a>guard){mask|=1<<i;continue;}if(b< -guard)continue;
        known=false;
        for(const h of [-guard*1.2,guard*1.2]){
          const cut=[...plane.slice(0,3),Math.fround(plane[3]-h)];
          const score=Math.min(h-a,b-h);
          const tag=cut.join();
          if(score>1e-5 && !used.has(tag) && (!split||score>split.score))split={cut,tag,score};
        }
      }return known?mask:16;
    });
    if(masks.includes(0))return leaf([0,0,0,0],poly);
    if(!split||depth>=levels||nodes.size>30000)return leaf(masks,poly);
    const {cut,tag}=split,next=new Set(used);next.add(tag);
    const branches=[-1,1].map(sign=>{
      // Overlap the children slightly around the GPU's rounded side test.
      const line=cut.slice();line[3]+=sign*.000002*(1+Math.max(...hi.map(Math.abs),...lo.map(Math.abs)));
      return restrict(poly,line,sign,6+depth);
    });
    if(branches.some(p=>p.length<4))return leaf(masks,poly);
    stats.gateSupportClips+=2;
    const a=visit(branches[0],next,depth+1),b=visit(branches[1],next,depth+1);
    if(a===b)return a;const key=[tag,a,b].join('/');
    if(nodes.has(key))return nodes.get(key);
    const index=put(...cut);put(a,b,0,1);nodes.set(key,index);return index;
  }
  const root=visit(points,new Set(),0);
  stats.gateSupportLeaves+=leaves.size;stats.gateSupportBranches+=nodes.size;
  const header=put(...lo,root);put(...hi,side);return header;
}
export function gateSupportShader(root){
  return `
    fn receiverGate(l:Light,p:vec3f,gate:i32,path:i32,base:ptr<function,Poly>)->bool{
      if(path<0){return false;}let addr=i32(zones[i32(zones[${root}].z)+path].w);if(addr<0){return false;}
      let lo=zones[addr];let hi=zones[addr+1];if(any(p<lo.xyz)||any(p>hi.xyz)){return false;}
      let s=shapes[gate];let depth=hi.w*dot(s.normal.xyz,s.center.xyz-p);
      if(depth<2e-7){(*base).n=0;return true;}
      if(depth<.0001){return false;}
      var node=i32(lo.w);let world=vec4f(p,1);
      loop{
        let desc=zones[node+1];let row=zones[node];
        if(desc.w<0.){
          let masks=vec4i(row);
          if(any(masks==vec4i(0))){(*base).n=0;return true;}
          if(all(masks==vec4i(15))){return true;}
          var canonical=(*base).n==4;
          if(canonical){canonical=all((*base).p[0]==vec2f(-1,-1))&&all((*base).p[1]==vec2f(1,-1))
            &&all((*base).p[2]==vec2f(1,1))&&all((*base).p[3]==vec2f(-1,1));}
          let steps=vec4i(zones[node+2]);var named=canonical;
          for(var j=0;j<4 && (*base).n>=3;j++){
            if(masks[j]==15){continue;}
            if(named && steps[j]== -1){continue;}
            if(named && steps[j]== -2){(*base).n=0;break;}
            let a=s.vertices[j].xyz;let b=s.vertices[(j+1)%4].xyz;
            let plane=line(l,cross(a-p,b-p)*hi.w,p);
            var mask=16u;if(canonical && masks[j]<16){mask=u32(masks[j]);}
            if(named && steps[j]>=0){mask=65536u+u32(steps[j]);}else{named=false;}
            zoneCut(base,plane,mask);canonical=false;
          }return true;
        }
        node=select(i32(desc.x),i32(desc.y),dot(row,world)>=0.);
      }return false;
    }`;
}
