// A finite opaque backing and closer parallel sheets can share one outgoing
// response from a ball. In the projection from *every* possible departure,
// the nearer rectangles lie strictly inside the backing. Their depth order
// is fixed. The outer silhouette is still an interface with the rest of
// the scene. Only the covered sheets lose their camera-space image edges.
import {pencilEnvelope,outsideEnvelope} from './pencil-envelope.js';
import {along,dot,minus} from './region-geometry.js';

const corners=(lo,hi)=>Array.from({length:8},(_,i)=>lo.map((x,k)=>i&(1<<k)?hi[k]:x));
function axisOf(s){return s.n.findIndex((x,k)=>Math.abs(x)===1 && s.n.every((v,j)=>j===k || v===0) && s.v.every(q=>q[k]===s.c[k]));}
const physicalSide=(s,p)=>Number(dot(s.n,minus(p,s.c))<0);
function inSheet(s,q,pad){return s.sides.every((n,k)=>dot(n,minus(q,s.v[k]))>=pad);}
function covers(back,front,eyes,k,pad){
  for(const p of eyes)for(const v of front.v){
    const tau=(back.c[k]-p[k])/(v[k]-p[k]);
    if(tau<=1 || !inSheet(back,along(p,minus(v,p),tau),pad))return false;
  }
  return true;
}
export function terminalSheetStacks(ball,shapes,drawings,work){
  const stacks=[];
  if(!drawings?.size)return stacks;
  const eyes=corners(ball.lo,ball.hi);
  const eligible=shapes.filter(s=>!s.r && (s.kind===0 || s.kind===2) && axisOf(s)>=0 &&
    !s.contactLinks.length && drawings.has(2*s.i+physicalSide(s,ball.c)));
  for(const back of eligible){
    const k=axisOf(back),delta=back.c[k]-ball.c[k],sign=Math.sign(delta);
    const pad=1e-5*(1+ball.r+Math.abs(delta));
    if(Math.abs(delta)<=ball.r+pad)continue;
    const front=eligible.filter(s=>s!==back && axisOf(s)===k && sign*(s.c[k]-ball.c[k])>ball.r+pad &&
      sign*(back.c[k]-s.c[k])>pad && covers(back,s,eyes,k,4*pad));
    if(!front.length)continue;
    front.sort((a,b)=>sign*(a.c[k]-b.c[k]));
    if(front.some((s,i)=>i && Math.abs(s.c[k]-front[i-1].c[k])<pad))continue;
    const envelope=pencilEnvelope([...eyes,...back.v]),members=[...front,back];
    let clear=true;
    for(const other of shapes){
      if(other===ball || members.includes(other))continue;
      work.stackObstacleProofs=(work.stackObstacleProofs??0)+1;
      if(outsideEnvelope(other,envelope))continue;
      if(!other.r){
        if(envelope.some(([x,y,z,h])=>other.v.every(q=>x*q[0]+y*q[1]+z*q[2]>h)))continue;
        // A supporting sheet tangent to the ball at launch cannot be met on
        // a subsequent positive-length leg strictly into its same halfspace.
        const h=dot(other.n,minus(ball.c,other.c)),dist=Math.sign(h);
        if(Math.abs(h)>=ball.r*Math.hypot(...other.n) &&
          back.v.every(q=>dist*dot(other.n,minus(q,other.c))>pad))continue;
      }
      clear=false;break;
    }
    if(!clear)continue;
    const sides=members.map(s=>physicalSide(s,ball.c));
    const parallel=back.sides.every(n=>n.filter(x=>x!==0).length===1);
    const u=(k+1)%3,v=(k+2)%3;
    const coversRay=(p,d,counters)=>{
      counters.stackCoverageReads=(counters.stackCoverageReads??0)+1;
      if(sign*d[k]<=0)return;
      const depth=(back.c[k]-p[k])/d[k];
      if(depth<=2e-6)return;
      const x=p[u]+depth*d[u],y=p[v]+depth*d[v];
      if(x<back.lo[u] || x>back.hi[u] || y<back.lo[v] || y>back.hi[v])return;
      if(!parallel && !inSheet(back,along(p,d,depth),0))return;
      if((p[0]-ball.c[0])*d[0]+(p[1]-ball.c[1])*d[1]+(p[2]-ball.c[2])*d[2]<0)return;
      if(ball.contactLinks.some(l=>Math.hypot(p[0]-l.q[0],p[1]-l.q[1],p[2]-l.q[2])<=4e-7))return;
      counters.stackCoverageHits=(counters.stackCoverageHits??0)+1;
      return depth;
    };
    const read=(p,d,counters)=>{
      if(!coversRay(p,d,counters))return;
      for(let j=0;j<members.length;j++){
        const s=members[j],t=(s.c[k]-p[k])/d[k];
        if(s!==back){
          counters.stackForegroundTests=(counters.stackForegroundTests??0)+1;
          if(!inSheet(s,along(p,d,t),-2e-7))continue;
        }
        return {id:s.i,s,t,side:sides[j],n:s.n,face:-1};
      }
    };
    stacks.push({ball,back,members,sides,envelope,read,coversRay});
  }
  // A larger backing also covers all the internal boundaries of nested
  // candidates. Publish just its function and its physical silhouette.
  return stacks.filter(s=>!stacks.some(o=>o!==s && o.members.includes(s.back)));
}
