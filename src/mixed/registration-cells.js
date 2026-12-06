// Restrict a finite-source registration to the receiver's authored material
// charts. A straight path through a gate is contained in the two endpoint
// hulls on either side. Their separation from a body certifies a zero mask.
import {uvOf,uvPoint} from './sheet-coordinates.js';
import {at,dot,sub} from './geometry.js';
import {pencilEnvelope,outsideEnvelope} from './pencil-envelope.js';

const sources=new WeakMap(),geometry=new WeakMap();
function bounds(body){
  if(geometry.has(body))return geometry.get(body);
  const box=body.fillet?body.shadow.full.bounds:body.radius?body.center.map(v=>[v-body.radius,v+body.radius]):
    [0,1,2].map(k=>[Math.min(...body.vertices.map(p=>p[k])),Math.max(...body.vertices.map(p=>p[k]))]);
  const result={lo:box.map(b=>b[0]),hi:box.map(b=>b[1])};geometry.set(body,result);return result;
}
function covered(receiver,target,s){
  if(!s.vertices || !s.sides)return false;
  // A planar sheet covers the full pencil when every extremal segment
  // crosses its interior. Each edge determinant is separately affine in
  // the two endpoints. A strict margin also excludes grazing contacts.
  const h=dot(s.n,sub(receiver[0],s.center)),sign=Math.sign(h);
  if(!sign)return false;
  const ends=target.map(q=>-sign*dot(s.n,sub(q,s.center)));
  if(ends.some(v=>v<1e-6))return false;
  for(const p of receiver){
    const depth=sign*dot(s.n,sub(p,s.center));if(depth<1e-6)return false;
    for(let j=0;j<target.length;j++){
      const q=at(p,sub(target[j],p),depth/(depth+ends[j]));
      if(s.sides.some((n,i)=>dot(n,sub(q,s.vertices[i]))<1e-6))return false;
    }
  }
  return true;
}
function interval(knots,t){
  let i=0,j=knots.length-1;
  while(j-i>1){const m=(i+j)>>1;if(t<knots[m])j=m;else i=m;}
  return i;
}
export function registrationCell(path,s,p,n,ignoreRegion){
  if(!path.pane || path.mirror || !s?.ku || !n || ignoreRegion)return;
  const side=Number(dot(n,s.n)<0),ku=s.ku[side],kv=s.kv[side];
  const [u,v]=uvOf(s,p);
  if(!(u>=0 && u<=1 && v>=0 && v<=1))return;
  const q=uvPoint(s,u,v);if(Math.max(...q.map((x,k)=>Math.abs(x-p[k])))>1e-8)return;
  let source=sources.get(path);
  if(!source || source.blockers!==path.blockers){
    const light=path.source;
    const lamp=[[-1,-1],[1,-1],[1,1],[-1,1]].map(([u,v])=>at(at(light.center,light.axisU,u),light.axisV,v));
    const gate=path.pane.vertices,hull=pencilEnvelope([...gate,...lamp]);
    source={blockers:path.blockers,lamp,gate,after:new Set(path.blockers.filter(b=>!outsideEnvelope(bounds(b),hull))),charts:new WeakMap()};
    sources.set(path,source);
  }
  let chart=source.charts.get(ku);
  if(!chart){chart=new Map();source.charts.set(ku,chart);}
  const i=interval(ku,u),j=interval(kv,v),key=i+ku.length*j;
  if(chart.has(key))return chart.get(key);
  const receivers=[[i,j],[i+1,j],[i+1,j+1],[i,j+1]].map(([a,b])=>uvPoint(s,ku[a],kv[b]));
  const near=pencilEnvelope([...receivers,...source.gate]),direct=pencilEnvelope([...receivers,...source.lamp]);
  const candidates=[];let dark=false;
  for(const b of path.blockers){
    if(b===s)continue;
    const box=bounds(b);
    if(outsideEnvelope(box,direct) || (!source.after.has(b) && outsideEnvelope(box,near)))continue;
    if(covered(receivers,source.gate,b) || covered(receivers,source.lamp,b)){dark=true;break;}
    candidates.push(b);
  }
  const cell={dark,candidates};chart.set(key,cell);return cell;
}
