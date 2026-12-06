// A receiver event at one named corner has three regions (negative,
// coincident, positive). Compile the cyclic operands on each side and keep
// the rounded coincident case. Stop at an unresolved multi-corner event.
// Each emitted alternative receives the original polygon rotation.
import {determinantDistance} from './silhouette-support.js';
const mag=x=>Math.max(Math.abs(x[0]),Math.abs(x[1]));
const times=(x,y)=>{const v=x.flatMap(a=>y.map(b=>a*b));return [Math.min(...v),Math.max(...v)];};
export function distances(vertices,line) {
  return vertices.map(v=>{
    const x=times(v[0],line[0]),y=times(v[1],line[1]),z=line[2];
    const error=1e-6*(1+mag(x)+mag(y)+mag(z));
    const broad=[x[0]+y[0]+z[0]-error,x[1]+y[1]+z[1]+error];
    if(broad[0]>0||broad[1]<0||!line.support)return broad;
    const strong=determinantDistance(v,line.support);
    if(!strong)return broad;
    const lo=Math.max(broad[0],strong[0]),hi=Math.min(broad[1],strong[1]);
    return lo<=hi?[lo,hi]:broad;
  });
}
export function crossing(a,b,d,e,line){
  const min=r=>r[0]*r[1]>0?Math.min(...r.map(Math.abs)):0;
  const low=Math.max(0,min(d)/(min(d)+mag(e)||1)-1e-6),high=Math.min(1,mag(d)/(mag(d)+min(e)||1)+1e-6);
  const v=a.map((p,k)=>[Math.min(...[low,high].map(t=>(1-t)*p[0]+t*b[k][0]))-2e-6,
    Math.max(...[low,high].map(t=>(1-t)*p[1]+t*b[k][1]))+2e-6]);
  const residual=f=>4e-6*(1+f.coefficients.reduce((s,v)=>s+v.reduce((q,x)=>q+Math.abs(x),0),0));
  v.support=[{line:line.support,error:line.support.error+residual(line.support)}];
  const edge=a.support?.find(x=>b.support?.some(y=>y.line===x.line));
  if(edge){
    const other=b.support.find(x=>x.line===edge.line);
    v.support.push({line:edge.line,error:Math.max(edge.error,other.error)+residual(edge.line)});
  }
  return v;
}
// A clipping history can reach the same cyclic set of physical supports by
// several floating-point paths. Merge the ranges of those histories before
// certifying the next corner event. Named actions still interpolate the
// original operands at the packet arithmetic site.
function mergedVertex(a,b) {
  if(a===b)return a;
  const out=a.map(([lo,hi],k)=>[Math.min(lo,b[k][0]),Math.max(hi,b[k][1])]);
  out.support=(a.support??[]).map(f=>{
    const g=b.support.find(s=>s.line===f.line);
    return {line:f.line,error:Math.max(f.error,g.error)};
  });
  return out;
}
export function hullVariants(initial,rotations,tail,termLine,limit=64) {
  if(!tail.length)return null;
  const names=new WeakMap(), nodes=[];
  let serial=0;
  function tag(v){
    return (v.support??[]).map(({line})=>{
      if(!names.has(line))names.set(line,++serial);
      return names.get(line);
    }).sort((a,b)=>a-b).join('.');
  }
  let current=[{vertices:initial,offsets:rotations,parents:[]}];
  for(let step=0;step<tail.length && current.length && nodes.length<limit;step++){
    const line=termLine(tail[step]);
    if(!line?.support)break;
    const next=new Map();
    for(const group of current){
      const {vertices,offsets,parents}=group,n=vertices.length;
      if(n<3 || n>15 || nodes.length===limit)continue;
      const d=distances(vertices,line),events=[];
      const signs=d.map(([a,b],i)=>{if(a>0)return 1;if(b<0)return -1;events.push(i);return 0;});
      if(events.length>2 || events.length===n){
        // The rounded cone can make several corner signs uncertain at once.
        // An identity cut leaves every operand (and the polygon rotation)
        // intact. Its normal arithmetic can rejoin the next prepared stage.
        if(signs.includes(-1) || step+1===tail.length)continue;
        const action=[0,0,-1,-1];
        for(const parent of parents)parent[3]=nodes.length;
        nodes.push({row:[n,-2,-1,0],offsets,actions:[action]});
        const key=offsets.join()+':'+vertices.map(tag).join('/');
        const shared=next.get(key);
        if(shared){
          shared.vertices=shared.vertices.map((v,i)=>mergedVertex(v,vertices[i]));
          shared.parents.push(action);
        }else next.set(key,{vertices,offsets,parents:[action]});
        continue;
      }
      const node={row:[n,events[0]??-1,events[1]??-1,0],offsets,actions:[]};
      for(const parent of parents)parent[3]=nodes.length;
      nodes.push(node);
      const intersections=new Map();
      for(let k=0;k<3**events.length;k++){
        let digit=k;
        for(const i of events){signs[i]=digit%3-1;digit=Math.floor(digit/3);}
        let keep=0,cross=0;const vs=[],starts=[];
        for(let i=0;i<n;i++){
          const j=(i+1)%n;starts.push(vs.length);
          if(signs[i]>=0){keep|=1<<i;vs.push(vertices[i]);}
          if(signs[i]*signs[j]<0){
            cross|=1<<i;
            if(!intersections.has(i))intersections.set(i,crossing(vertices[i],vertices[j],d[i],d[j],line));
            vs.push(intersections.get(i));
          }
        }
        const op=vs.length<3?-2:keep===(1<<n)-1?-1:1;
        const action=[keep,cross,op,-1];node.actions.push(action);
        if(op===-2 || step+1===tail.length || nodes.length>=limit || vs.length>15)continue;
        const turns=offsets.map(i=>starts[i]%vs.length),key=turns.join()+':'+vs.map(tag).join('/');
        const shared=next.get(key);
        if(shared){
          shared.vertices=shared.vertices.map((v,i)=>mergedVertex(v,vs[i]));
          shared.parents.push(action);
        }else next.set(key,{vertices:vs,offsets:turns,parents:[action]});
      }
    }
    current=[...next.values()];
  }
  return nodes.length?nodes:null;
}
export function storeHullVariants(nodes,put,data,stats,cache) {
  if(!nodes)return -1;
  const heads=nodes.map(()=>-1);
  for(let i=nodes.length-1;i>=0;i--){
    const n=nodes[i];
    const actions=n.actions.map(([a,b,op,child])=>[a,b,op,child<0?-1:heads[child]]);
    const key=[n.row.slice(0,3),n.offsets,actions].join('/');
    if(cache.has(key)){heads[i]=cache.get(key);continue;}
    const head=put(...n.row);put(...n.offsets);data[4*head+3]=data.length/4;
    for(const row of actions)put(...row);
    heads[i]=head;cache.set(key,head);
  }
  stats.hullVariantNodes=cache.size;
  return heads[0];
}
