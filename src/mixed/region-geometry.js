// Geometry used during pose preparation. Each intersection names a single
// supporting plane or sphere root that the drawing expression can project.
import {lightingShape} from './lighting-zones.js';
import {visibilityBounds,meetsRay,directionDirectory} from './visibility-bounds.js';
const visibilityTrees=new WeakMap(),interiorTrees=new WeakMap(),departures=new WeakMap();
const eyeDirectories=new WeakMap();
export function prepareEyeVisibility(shapes,p){
  const charts=[];
  eyeDirectories.set(p,{shapes,at(d){
    let axis=Math.abs(d[0])>=Math.abs(d[1])?0:1;
    if(Math.abs(d[2])>Math.abs(d[axis]))axis=2;
    if(!d[axis])return visibilityTrees.get(shapes);
    const face=2*axis+Number(d[axis]>0);
    if(!charts[face])charts[face]=directionDirectory(shapes,p,p,axis,Math.sign(d[axis]));
    return charts[face](d);
  }});
}
export const plus=(a,b)=>a.length===3?[a[0]+b[0],a[1]+b[1],a[2]+b[2]]:a.map((v,k)=>v+b[k]);
export const minus=(a,b)=>a.length===3?[a[0]-b[0],a[1]-b[1],a[2]-b[2]]:[a[0]-b[0],a[1]-b[1]];
export const times=(a,t)=>a.length===3?[a[0]*t,a[1]*t,a[2]*t]:a.map(v=>v*t);
export const dot=(a,b)=>a.length===3?a[0]*b[0]+a[1]*b[1]+a[2]*b[2]:a[0]*b[0]+a[1]*b[1];
export const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
export const unit=a=>times(a,1/(Math.hypot(...a)||1));
export const along=(p,d,t)=>p.length===3?[p[0]+d[0]*t,p[1]+d[1]*t,p[2]+d[2]*t]:[p[0]+d[0]*t,p[1]+d[1]*t];
export const reflect=(d,n)=>along(d,n,-2*dot(d,n));
export function poseBasis({position,yaw,pitch,fov},aspect){
  const c=Math.cos(yaw),s=Math.sin(yaw),v=Math.cos(pitch),t=Math.sin(pitch),z=Math.tan(fov/2);
  return {p:position,d:[s*v,t,-c*v],r:times([c,0,s],z*aspect),v:times([s*t,-v,-c*t],z)};
}
export function sceneGeometry(geo,bank){
  return Array.from({length:geo.length/44},(_,i)=>{
    const s=lightingShape(geo,bank,i),g=geo.subarray(44*i);
    s.emission=Array.from(bank.subarray(4*g[27],4*g[27]+3));
    s.hullTable=g[40];s.mediumIndex=g[35];
    if(i===0)s.coefficientRows=bank[4*g[33]]; // first knot offset after settled RGB rows
    s.contactLinks=Array.from({length:g[37]},(_,j)=>{
      const at=4*(g[36]+2*j);
      return {q:Array.from(bank.subarray(at,at+3)),target:bank[at+3],direction:Array.from(bank.subarray(at+4,at+7))};
    });
    if(s.r===0 && s.kind===0 && s.nd===1){
      const meta=4*g[32],knots=4*g[33];
      s.orbitBasis={bases:[bank[meta],bank[meta+1]],knots:[Array.from(bank.subarray(knots,knots+4)),Array.from(bank.subarray(knots+4,knots+8))]};
    }
    s.kernel=bank[4*g[32]+3];s.emissionOnly=bank[4*g[32]]<0;
    s.sides=s.v.map((_,j)=>Array.from(bank.subarray(4*(g[34]+j),4*(g[34]+j)+3)));
    s.half=[g[11],g[15],g[19]];
    s.mat=Array.from(bank.subarray(4*g[31],4*g[31]+4));
    return s;
  });
}
// Between two crossings of the inner box planes the squared distance to
// its core is a single quadratic. Name the contributing local axes, sides,
// and root. The shader evaluates only that piece.
export function roundedHit(s,p,d,limit,work){
  const axes=s.v.slice(0,3),q=minus(p,s.c),o=axes.map(n=>dot(n,q)),v=axes.map(n=>dot(n,d));
  const radius=-s.r,core=s.half.map(h=>h-radius),cuts=[];
  let enter=-Infinity,leave=Infinity,near=0,far=0;
  for(let k=0;k<3;k++){
    if(v[k]===0){if(Math.abs(o[k])>s.half[k])return null;continue;}
    const a=(-s.half[k]-o[k])/v[k],b=(s.half[k]-o[k])/v[k];
    if(Math.min(a,b)>enter){enter=Math.min(a,b);near=1+2*k+Number(b<a);}
    if(Math.max(a,b)<leave){leave=Math.max(a,b);far=1+2*k+Number(b>a);}
    for(const sign of [-1,1])cuts.push({t:(sign*core[k]-o[k])/v[k],plane:7+2*k+Number(sign>0)});
  }
  const lo=Math.max(1e-10,enter),hi=Math.min(leave,limit);if(hi<lo || leave<=1e-10)return null;
  function hit(t,bits,plane,outer){
    const local=along(o,v,t).map((x,k)=>Math.sign(x)*Math.max(0,Math.abs(x)-core[k]));
    return {t,face:bits+128*plane+(outer?2048:0),n:unit(axes.reduce((sum,v,i)=>along(sum,v,local[i]),[0,0,0]))};
  }
  function outer(t,plane){
    const k=(plane-1)>>1,sign=(plane-1)%2?1:-1,local=along(o,v,t);
    const off=local.map((x,j)=>Math.max(0,Math.abs(x)-core[j]));
    if(off.filter(x=>x>0).length<=1||dot(off,off)<=radius*radius)
      return hit(t,(1<<k)+(sign<0?8<<k:0),plane,true);
    return null;
  }
  if(enter>1e-10){const first=outer(enter,near);if(first)return first;}
  const sorted=[{t:lo,plane:enter>1e-10?near:0},...cuts.filter(c=>c.t>lo && c.t<hi).sort((a,b)=>a.t-b.t),{t:hi}];
  for(let j=1;j<sorted.length;j++){
    const a=sorted[j-1].t,b=sorted[j].t;if(b<=a)continue;
    const mid=a+(b-a)*.5,delta=[0,0,0],slope=[0,0,0];let bits=0;
    for(let k=0;k<3;k++){
      const x=o[k]+v[k]*mid;if(Math.abs(x)<=core[k])continue;
      bits|=1<<k;if(x<0)bits|=8<<k;
      slope[k]=v[k];delta[k]=(o[k]-Math.sign(x)*core[k])+v[k]*a;
    }
    const A=dot(slope,slope),B=dot(delta,slope),C=dot(delta,delta)-radius*radius,disc=B*B-A*C;
    if(A===0||disc<0)continue;
    if(work)work.roundedRoots=(work.roundedRoots??0)+1;
    const root=-B-(B>=0?1:-1)*Math.sqrt(disc),x=root/A,y=root===0?x:C/root;
    for(const high of [false,true]){
      const dt=high?Math.max(x,y):Math.min(x,y);
      if(dt>=0 && a+dt<=b && a+dt>1e-10)return hit(a+dt,bits+(high?64:0),sorted[j-1].plane,false);
    }
  }
  if(leave<=limit)return outer(leave,far);
  return null;
}
// A chord returned to a sphere cannot meet a body outside the ball
// enclosing its two endpoints. Keep intersecting and touching neighbours
// in their original order, including another surface inside the glass.
function interiorDirectory(shapes,s){
  let directories=interiorTrees.get(shapes);
  if(!directories){directories=new Map();interiorTrees.set(shapes,directories);}
  if(!directories.has(s)){
    const radius=s.r+1e-5,nodes=[];
    for(let i=0;i<shapes.length;i++){
      const {lo,hi}=shapes[i];let distance=0;
      for(let k=0;k<3;k++){
        const gap=Math.max(0,lo[k]-2e-5-s.c[k],s.c[k]-hi[k]-2e-5);
        distance+=gap*gap;
      }
      if(distance<=radius*radius)nodes.push({lo,hi,a:i,b:i+1,next:nodes.length+1});
    }
    directories.set(s,nodes);
  }
  return directories.get(s);
}
// A departing ray stays on one side of each coordinate plane through
// its origin. On a flat interface it also stays in one open hemisphere.
// These exclusions hold throughout the emitting shape's bounding box.
function departureDirectory(shapes,s,p,d,work){
  const pad=4e-5;
  if(p.some((v,k)=>v<s.lo[k]-pad || v>s.hi[k]+pad))return visibilityTrees.get(shapes);
  const normal=!s.r?s.n:null,h=normal?dot(normal,minus(p,s.c)):0;
  const side=normal && Math.abs(h)<pad?Math.sign(dot(normal,d)):0;
  const key=24*s.i+8*(side+1)+Number(d[0]>=0)+2*Number(d[1]>=0)+4*Number(d[2]>=0);
  let cache=departures.get(shapes);if(!cache){cache=new Map();departures.set(shapes,cache);}
  if(!cache.has(key)){
    const candidates=shapes.filter(other=>{
      if(other===s && s.r<=0)return false;
      for(let k=0;k<3;k++){
        if(d[k]>=0?other.hi[k]+2*pad<s.lo[k]:other.lo[k]-2*pad>s.hi[k])return false;
      }
      if(side){
        let support=0;
        for(let k=0;k<3;k++){
          const v=side*normal[k];support+=v*((v>=0?other.hi[k]:other.lo[k])-s.c[k]);
        }
        if(support< -4*pad)return false;
      }
      return true;
    });
    const tree=visibilityBounds(candidates);
    for(const node of tree)node.candidates=candidates;
    cache.set(key,{tree,candidates,angular:[]});
  }
  work.visibilityDepartureQueries=(work.visibilityDepartureQueries??0)+1;
  const {tree,candidates,angular}=cache.get(key);
  if(candidates.length<=5)return tree;
  let axis=Math.abs(d[0])>=Math.abs(d[1])?0:1;
  if(Math.abs(d[2])>Math.abs(d[axis]))axis=2;
  if(!d[axis])return tree;
  if(!angular[axis])angular[axis]=directionDirectory(candidates,s.lo,s.hi,axis,Math.sign(d[axis]));
  work.angularDepartureQueries=(work.angularDepartureQueries??0)+1;
  return angular[axis](d);
}
export function nearestSurface(shapes,p,d,owner,work){
  let best={id:-1,t:1e25,face:-1,n:[0,0,0],side:0};
  work.visibilitySearches++;
  if(owner>=0)for(const link of shapes[owner].contactLinks){
    if(dot(link.direction,d)<=0 || Math.hypot(...minus(p,link.q))>=4e-7)continue;
    const s=shapes[link.target],n=s.r>0?unit(minus(link.q,s.c)):s.n;
    return {id:s.i,t:0,face:-5,n,side:Number(dot(n,d)>0)};
  }
  if(!visibilityTrees.has(shapes))visibilityTrees.set(shapes,visibilityBounds(shapes));
  let tree=visibilityTrees.get(shapes),chord=0;
  const inv=d.map(x=>Math.abs(x)<1e-15?0:1/x),origin=shapes[owner];
  if(origin?.r>0){
    const off=minus(p,origin.c),t=-2*dot(off,d);
    if(t>2e-6){
      const tangent=cross(off,d),bound=(origin.r+1e-5)**2,end=along(off,d,t);
      if(dot(tangent,tangent)<origin.r*origin.r && dot(off,off)<=bound && dot(end,end)<=bound){
        tree=interiorDirectory(shapes,origin);chord=t;
        work.interiorVisibilityChords=(work.interiorVisibilityChords??0)+1;
      }
    }
  }
  if(origin && !chord)tree=departureDirectory(shapes,origin,p,d,work);
  if(!origin){
    const camera=eyeDirectories.get(p);
    if(camera?.shapes===shapes){
      tree=camera.at(d);work.angularEyeQueries=(work.angularEyeQueries??0)+1;
    }
  }
  for(let next=0;next<tree.length;){
    const node=tree[next++];
    work.visibilityGroupTests=(work.visibilityGroupTests??0)+1;
    if(!node.angular && !meetsRay(node.lo,node.hi,p,inv,best.t)){next=node.next;continue;}
    for(let i=node.a;i<node.b;i++){
      const s=node.candidates?node.candidates[i]:shapes[i];
      if(s.i===owner && s.r<=0)continue;
      work.visibilityShapeTests++;
      if((node.angular || node.b-node.a>1) && !meetsRay(s.lo,s.hi,p,inv,best.t))continue;
      let t,face=-1,n=s.n;
      if(s===origin && chord){
        t=chord;face=-4;n=unit(along(minus(p,s.c),d,t));
      }else if(s.r>0){
        const q=minus(p,s.c),v=dot(q,d),a=cross(q,d),disc=s.r*s.r-dot(a,a);
        if(disc<=0)continue;
        t=-v-Math.sqrt(disc);if(s.i===owner || t<=2e-6){face=s.i===owner?-4:-3;t=s.i===owner?-2*v:-v+Math.sqrt(disc);}else face=-2;
        n=unit(along(q,d,t));
      }else if(s.r<0){
        const hit=roundedHit(s,p,d,best.t);if(!hit)continue;
        ({t,face,n}=hit);
      }else{
        const slope=dot(n,d);if(Math.abs(slope)<1e-9)continue;
        t=dot(n,minus(s.c,p))/slope;
        if(t<=2e-6 || t>=best.t)continue;
        const q=along(p,d,t);
        if(s.sides.some((n,k)=>dot(n,minus(q,s.v[k]))< -2e-7))continue;
      }
      if(t>2e-6 && t<best.t)best={id:s.i,face,t,n,side:Number(dot(n,d)>0)};
    }
  }
  if(best.id>=0)for(const link of shapes[best.id].contactLinks){
    if(dot(link.direction,d)>=0 || Math.hypot(...minus(along(p,d,best.t),link.q))>=4e-7)continue;
    const s=shapes[link.target],n=s.r>0?unit(minus(link.q,s.c)):s.n;
    return {...best,id:s.i,n,side:Number(dot(n,d)>0),depthOwner:best.id,depthFace:best.face};
  }
  return best;
}
export function expressionStore(prefix){
  if(prefix && (prefix.length%4 || prefix.length/4>16777215))throw Error('Invalid material expression prefix');
  let used=prefix?.length??0,words=new Float32Array(Math.max(65536,used));
  if(prefix)words.set(prefix);
  let singles=new Uint32Array(16384),singleCount=0;
  let blocks=new Uint32Array(16384),hashes=new Uint32Array(blocks.length),lengths=new Uint32Array(blocks.length),blockCount=0;
  const bits=new Uint32Array(1),floats=new Float32Array(bits.buffer);
  function put(x,y,z,w){
    // Every reference is stored in a float32 lane. Negative tagged
    // references use -2-address, including the last representable index.
    if(used/4>16777214)throw Error('Region expression exceeds the exact float32 address range');
    if(used===words.length){const more=new Float32Array(Math.min(4*16777215,2*used));more.set(words);words=more;}
    const at=used/4;words[used++]=x;words[used++]=y;words[used++]=z;words[used++]=w;return at;
  }
  function wordHash(v){
    if((v|0)===v)return v;
    floats[0]=v;return bits[0];
  }
  function intern(rows){
    const flat=rows instanceof Float32Array,count=flat?rows.length/4:rows.length;
    if(count===1)return rowAddress(flat?rows:rows[0]);
    let hash=count;
    if(flat){for(let k=0;k<rows.length;k++)hash=Math.imul(hash^wordHash(rows[k]),16777619);}
    else for(const row of rows)for(let k=0;k<4;k++)hash=Math.imul(hash^wordHash(row[k]),16777619);
    hash=Math.imul(hash^(hash>>>16),0x45d9f3b);hash=(hash^(hash>>>16))>>>0;
    const mask=blocks.length-1;let i=hash&mask;
    while(blocks[i]){
      if(hashes[i]===hash && lengths[i]===count){
        const address=blocks[i]-1;let same=true,at=4*address;
        for(let j=0;j<count*4;j++){
          if(words[at+j]!==Math.fround(flat?rows[j]:rows[j>>2][j%4])){same=false;break;}
        }
        if(same)return address;
      }
      i=(i+1)&mask;
    }
    const address=used/4;
    if(flat){for(let j=0;j<rows.length;j+=4)put(rows[j],rows[j+1],rows[j+2],rows[j+3]);}
    else for(const row of rows)put(row[0],row[1],row[2],row[3]);
    blocks[i]=address+1;hashes[i]=hash;lengths[i]=count;
    if(++blockCount*3>=2*blocks.length){
      const old=blocks,h=hashes,n=lengths;
      blocks=new Uint32Array(2*old.length);hashes=new Uint32Array(blocks.length);lengths=new Uint32Array(blocks.length);
      const mask=blocks.length-1;
      for(let k=0;k<old.length;k++)if(old[k]){
        let slot=h[k]&mask;while(blocks[slot])slot=(slot+1)&mask;
        blocks[slot]=old[k];hashes[slot]=h[k];lengths[slot]=n[k];
      }
    }
    return address;
  }
  // Most material and donor instructions repeat with just one operand
  // changed. An open table stores their exact float32 rows in the arena and
  // keeps only the row address in its slots.
  function hash4(x,y,z,w){
    let h=Math.imul(wordHash(x),73856093)^Math.imul(wordHash(y),19349663)^Math.imul(wordHash(z),83492791)^Math.imul(wordHash(w),32452843);
    h=Math.imul(h^(h>>>16),0x45d9f3b);return h^(h>>>16);
  }
  function growSingles(){
    const next=new Uint32Array(singles.length*2),mask=next.length-1;
    for(const entry of singles)if(entry){
      const at=4*(entry-1);
      let i=hash4(words[at],words[at+1],words[at+2],words[at+3])&mask;
      while(next[i])i=(i+1)&mask;
      next[i]=entry;
    }
    singles=next;
  }
  function rowAddress(row){
    const x=Math.fround(row[0]),y=Math.fround(row[1]),z=Math.fround(row[2]),w=Math.fround(row[3]);
    const mask=singles.length-1;let i=hash4(x,y,z,w)&mask;
    while(singles[i]){
      const ref=singles[i]-1,at=4*ref;
      if(words[at]===x && words[at+1]===y && words[at+2]===z && words[at+3]===w)return ref;
      i=(i+1)&mask;
    }
    const addr=put(x,y,z,w);singles[i]=addr+1;
    if(++singleCount*3>=singles.length*2)growSingles();
    return addr;
  }
  // Many adjacent receiver regions share every donor or contour edge except
  // one. Pack their immutable operand references four per storage word.
  function references(rows,tag=0,edges=0){
    const packed=[[rows.length,tag,edges,0]];
    for(let i=0;i<rows.length;i+=4){
      const group=[0,0,0,0];for(let j=0;j<4 && i+j<rows.length;j++)group[j]=rowAddress(rows[i+j]);
      packed.push(group);
    }
    return intern(packed);
  }
  function seal(){
    blocks=hashes=lengths=singles=null;
    return words.subarray(0,used);
  }
  return {get data(){return words.subarray(0,used);},read:(at,k)=>words[4*at+k],put,intern,references,seal};
}
