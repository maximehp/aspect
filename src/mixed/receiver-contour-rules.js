// A witness never decides visibility. Bound the roots of every relevant
// half-plane along an oriented aperture edge over a rectangle of material UV.
// If the largest lower and smallest upper roots have unique owners, retain
// those support IDs. A mask disjoint from even the outer root bounds misses
// everywhere in the rectangle, including its interior.
import {along,minus,cross,dot} from './region-geometry.js';
const pad=1.5e-6;
const unchanged={kind:0},empty={kind:1},unknown={kind:2};
const end=(id,t)=>({id,lo:t,hi:t});
const first=end(-1,-1),last=end(-2,1);
function support({c,guards},x,y,rx,ry,side){

  let active=true;
  for(const [a,b,k] of guards){
    const z=a*x+b*y+k,span=Math.abs(a)*rx+Math.abs(b)*ry;
    const error=pad*(Math.abs(a)+Math.abs(b)+Math.abs(k));
    if(z+span< -error)return {off:true};
    if(z-span<=error){
      if(side && a===-side[0] && b===-side[1] && k===-side[2])return {off:true};
      if(side && a===side[0] && b===side[1] && k===side[2])continue;
      active=false;
    }
  }
  const terms=[0,1,2].map(i=>{
    const a=c[1][i],b=c[2][i],z=c[0][i]+a*x+b*y;
    return {z,a:a*rx,b:b*ry,span:Math.abs(a)*rx+Math.abs(b)*ry,
      err:pad*(Math.abs(c[0][i])+Math.abs(a)+Math.abs(b))};
  });
  const vectors=['z','a','b'].map(k=>terms.map(s=>s[k]));
  return {active,t:terms,vectors,c};
}
// Enclose A*B-C*D by its centered polynomial. Keeping the linear terms
// together avoids losing exact parallelism just because the wall is wide.
function minor(A,B,C,D){
  const q=A.z*B.z-C.z*D.z;
  const da=A.a*B.z+A.z*B.a-C.a*D.z-C.z*D.a;
  const db=A.b*B.z+A.z*B.b-C.b*D.z-C.z*D.b;
  const err=(p,s)=>p.err*(Math.abs(s.z)+s.span+s.err)+s.err*(Math.abs(p.z)+p.span);
  const radius=Math.abs(da)+Math.abs(db)+A.span*B.span+C.span*D.span+err(A,B)+err(C,D)+
    pad*((Math.abs(A.z)+A.span)*(Math.abs(B.z)+B.span)+(Math.abs(C.z)+C.span)*(Math.abs(D.z)+D.span));
  return [q-radius,q+radius];
}
function determinant(p,q,r){
  return p[0]*(q[1]*r[2]-q[2]*r[1])+p[1]*(q[2]*r[0]-q[0]*r[2])+p[2]*(q[0]*r[1]-q[1]*r[0]);
}
// For constraints H and J the sign of t(H)-t(J) is the opposite
// of det(E,H,J) times the two slope signs. Expand the cubic about
// the box center. Sum coefficients of identical monomials before bounding.
function determinantSign(e,h,j){
  const terms=[0,0,0,0,0,0,0,0,0,0,0,0,0],indices=[0,1,4];
  for(let i=0;i<3;i++)for(let k=0;k<3;k++)for(let l=0;l<3;l++)
    terms[indices[i]+indices[k]+indices[l]]+=determinant(e.vectors[i],h.vectors[k],j.vectors[l]);
  const scale=s=>Math.max(...s.t.map(p=>Math.abs(p.z)+p.span+p.err));
  const err=s=>Math.max(...s.t.map(p=>p.err));
  const E=scale(e),H=scale(h),J=scale(j);
  const error=6*(err(e)*H*J+E*err(h)*J+E*H*err(j)+pad*E*H*J);
  const radius=terms.slice(1).reduce((a,x)=>a+Math.abs(x),error);
  return Math.abs(terms[0])>radius?Math.sign(terms[0]):0;
}
// When two contour supports share a world endpoint, intersecting their
// projected lines returns the projection of that endpoint. Test the third
// physical edge against that vertex directly. Its signed volume is AFFINE
// on the receiver. This avoids subtracting almost equal cubics at a fillet.
function incidences(segments,receiver,anchor){
  const points=new Map(),ends=segments.map(s=>s && [s.a,s.b].map(p=>{
    const key=p.join(',');
    if(!points.has(key))points.set(key,{p,index:points.size});
    return points.get(key);
  }));
  const hv=new Map();
  function signedEdge(edge,vertex){
    const key=edge*points.size+vertex.index;
    if(!hv.has(key)){
      const s=segments[edge],normal=cross(minus(vertex.p,s.a),minus(s.b,s.a));
      const v=receiver.v.map(p=>s.sign*dot(normal,minus(p,s.a)));
      const err=64*Number.EPSILON*Math.max(...receiver.v.flatMap(p=>minus(p,s.a).map(Math.abs)))*
        Math.max(...minus(vertex.p,s.a).map(Math.abs))*Math.max(...minus(s.b,s.a).map(Math.abs));
      hv.set(key,[v[0],v[1]-v[0],v[3]-v[0],err]);
    }
    return hv.get(key);
  }
  const depths=receiver.v.map(p=>dot(anchor.n,minus(anchor.v[0],p)));
  for(const vertex of points.values()){
    const d=receiver.v.map(p=>dot(anchor.n,minus(vertex.p,p)));
    vertex.forward=depths.every(x=>x>1e-8) && d.every(x=>x>1e-8) ||
      depths.every(x=>x< -1e-8) && d.every(x=>x< -1e-8);
  }
  const axes=[1,3].map(i=>minus(anchor.v[i],anchor.v[0]));
  const normal=cross(axes[0],axes[1]),area2=dot(normal,normal);
  const dual=[cross(axes[1],normal),cross(normal,axes[0])];
  const wall=[1,3].map(i=>minus(receiver.v[i],receiver.v[0]));
  function projectedBox(x,y,rx,ry){
    const corners=[-1,1].flatMap(i=>[-1,1].map(j=>{
      const p=along(along(receiver.v[0],wall[0],x+i*rx),wall[1],y+j*ry);
      return {p,depth:dot(anchor.n,minus(anchor.v[0],p))};
    }));
    const cache=new Map();
    return vertex=>{
      if(!cache.has(vertex)){
        const q=corners.map(({p,depth})=>{
          const d=minus(vertex.p,p),h=dot(anchor.n,d);
          if(Math.abs(h)<1e-8 || h*depth<=0)return;
          const point=minus(along(p,d,depth/h),anchor.v[0]);
          return dual.map(a=>dot(a,point)/area2);
        });
        cache.set(vertex,q.every(Boolean)?[0,1].map(i=>[Math.min(...q.map(v=>v[i])),Math.max(...q.map(v=>v[i]))]):null);
      }
      return cache.get(vertex);
    };
  }
  return {ends,signedEdge,projectedBox};
}
function edgeRule(e,lines,inc,x,y,rx,ry,project){
  const line=lines[e.id];
  if(line.off)return {...e,arcs:[]};
  const [a,b,c]=line.t;
  const mag=s=>Math.max(0,Math.abs(s.z)-s.span-s.err);
  const top=s=>Math.abs(s.z)+s.span+s.err;
  const ax=mag(a)>top(b),ay=mag(b)>top(a);
  if(!(ax || ay))return e; // An inactive contour has zero xy and emits no arc.
  const pivot=ax?a:b,sgn=Math.sign(pivot.z);
  const cuts=new Map(),orders=new Map();
  function relative(vertex,h){
    const endpoints=inc.ends[h.id];
    if(!vertex?.forward || !endpoints)return;
    if(endpoints.includes(vertex))return 0;
    const [k,a,b,err]=inc.signedEdge(h.id,vertex);
    const z=k+a*x+b*y,span=Math.abs(a)*rx+Math.abs(b)*ry+err+
      32*Number.EPSILON*(Math.abs(k)+Math.abs(a)+Math.abs(b));
    return Math.abs(z)>span?Math.sign(z)*(h.kind===3?1:-1):0;
  }
  function compare(l,r){
    const pos=relative(l.vertex,r);
    if(pos!==undefined)return pos;
    const rev=relative(r.vertex,l);
    if(rev!==undefined)return -rev;
    return -determinantSign(line,lines[l.id],lines[r.id])*(l.kind===r.kind?1:-1);
  }
  function strict(l,r){
    if(l.id===r.id)return false;
    if(l.hi<r.lo)return true;
    if(l.lo>=r.hi || l.id<0 || r.id<0)return false;
    const key=l.id*lines.length+r.id;
    if(!orders.has(key)){
      const sign= -compare(l,r);
      orders.set(key,sign);orders.set(r.id*lines.length+l.id,-sign);
    }
    return orders.get(key)>0;
  }
  const below=(a,b)=>a.id===b.id || strict(a,b);
  function cut(id){
    if(cuts.has(id))return cuts.get(id);
    const h=lines[id];let result=unchanged;
    if(!h.off){
      const [i,j,k]=h.t,den=minor(i,b,j,a),num=ax?minor(i,c,k,a):minor(j,c,k,b);
      if(sgn<0){const low=num[0];num[0]=-num[1];num[1]=-low;}
      // The signed half-plane value times |pivot| is den*t-num.
      const margin=4e-7*top(pivot);
      const extent=Math.max(Math.abs(den[0]),Math.abs(den[1]));
      if(-extent-num[1]>margin)result=unchanged;
      else if(h.active && extent-num[0]<-margin)result=empty;
      else if(h.active && (den[0]>margin || den[1]<-margin)){
        const q=[num[0]/den[0],num[0]/den[1],num[1]/den[0],num[1]/den[1]];
        const vertex=inc.ends[e.id]?.find(v=>inc.ends[id]?.includes(v));
        const lower=den[0]>0;
        result={kind:lower?3:4,id,vertex,lo:Math.min(...q)-pad,hi:Math.max(...q)+pad};
        // Projection of a fixed world vertex onto the rectangular opening
        // is linear-fractional in material position. For a fixed-sign
        // denominator its extrema on this rectangle occur at its corners.
        if(vertex?.forward){
          const box=project(vertex),sign=ax?-sgn:sgn;
          if(box){
            const [lo,hi]=box[ax?1:0];
            const delta=16*pad*(1+Math.max(Math.abs(lo),Math.abs(hi)))/
              Math.min(Math.abs(den[0]),Math.abs(den[1]));
            result.lo=Math.max(result.lo,(sign>0?lo:-hi)-delta);
            result.hi=Math.min(result.hi,(sign>0?hi:-lo)+delta);
          }
        }
        // Our initial interval is |free aperture coordinate| <= 1. A
        // fixed chart edge can be that very bound, identically on the wall.
        const free=ax?1:0,orientation=ax?-sgn:sgn;
        for(const t of [-1,1])if(h.c.every(row=>row[1-free]===0 && row[2]===-t*orientation*row[free])){
          result=lower===(t<0)?unchanged:empty;break;
        }
      }else result=unknown;
    }
    cuts.set(id,result);return result;
  }
  function clip(ids,base,tie){
    const bounds=base.slice(),uncertain=[];
    for(const id of ids){
      if(id===e.id){
        if(!tie)return null;
        continue;
      }
      const h=cut(id);
      if(h===empty)return null;
      if(h===unknown)uncertain.push(id);
      if(h.kind>2 && !bounds.includes(h))bounds.push(h);
    }
    const lows=bounds.filter(s=>s.kind===3 || s===first),highs=bounds.filter(s=>s.kind===4 || s===last);
    const lo=Math.max(...lows.map(s=>s.lo)),hi=Math.min(...highs.map(s=>s.hi));
    if(lo>hi)return null;
    const lower=lows.filter(s=>s.hi>=lo && !lows.some(t=>strict(s,t)));
    const upper=highs.filter(s=>s.lo<=hi && !highs.some(t=>strict(t,s)));
    if(lower.some(l=>upper.some(h=>strict(h,l))))return null;
    // Multiple winning supports or a near-coplanar support retain their
    // original tie handling. They need no tests against the omitted limits.
    const keep=new Set([...lower,...upper].map(h=>h.id).concat(uncertain));
    return {lo,hi,bounds:[...lower,...upper],ids:ids.filter(id=>keep.has(id)),
      certain:uncertain.length===0 && lower.length===1 && upper.length===1 && below(lower[0],upper[0]),
      lower:lower[0],upper:upper[0]};
  }
  const own=clip(e.own,[first,last]);
  if(!own)return {...e,arcs:[]};
  const masks=[],holes=[];
  let direct=own.certain;
  for(const m of e.masks){
    const h=clip(m.ids,own.bounds,e.g===0 || m.index<e.g);
    if(!h)continue;
    if(!h.ids.length || own.certain && h.certain && own.lower.id===h.lower.id && own.upper.id===h.upper.id)
      return {...e,arcs:[]};
    masks.push({...m,ids:h.ids,ends:own.certain && h.certain?[h.lower.id,h.upper.id]:undefined});
    holes.push(h);direct &&=h.certain;
  }
  if(direct){
    const order=holes.slice().sort((a,b)=>strict(a.lower,b.lower)?-1:strict(b.lower,a.lower)?1:0);
    let cursor=own.lower,previous=own.lower;
    const arcs=[];
    for(const h of order){
      if(!below(previous,h.lower)){direct=false;break;}
      previous=h.lower;
      if(below(cursor,h.lower)){if(cursor.id!==h.lower.id)arcs.push([cursor.id,h.lower.id]);cursor=h.upper;}
      else if(below(h.lower,cursor)){
        if(below(cursor,h.upper))cursor=h.upper;
        else if(!below(h.upper,cursor)){direct=false;break;}
      }else{direct=false;break;}
    }
    if(direct && below(cursor,own.upper)){
      if(cursor.id!==own.upper.id)arcs.push([cursor.id,own.upper.id]);
      return {...e,arcs};
    }
  }
  // An unresolved mask can change one gap without changing the order of
  // its neighboring slats. Emit the proven disjoint sequence in that order.
  const sequence=masks.map((m,i)=>({m,h:holes[i]})).sort((a,b)=>(a.h.lo+a.h.hi)-(b.h.lo+b.h.hi));
  const ordered=sequence.every(({h},i)=>!i || sequence[i-1].h.hi<h.lo ||
    sequence[i-1].h.certain && h.certain && below(sequence[i-1].h.upper,h.lower));
  const retained=new Set(own.ids);
  return {...e,own:own.ids,exclude:e.exclude.filter((_,i)=>retained.has(e.own[i])),
    ends:own.certain?[own.lower.id,own.upper.id]:undefined,ordered,masks:ordered?sequence.map(s=>s.m):masks};
}
function size(edges){
  return edges.reduce((sum,e)=>sum+(e.arcs?e.arcs.length:1+(e.ends?1:e.own.length)+e.masks.reduce((a,m)=>a+(m.ends?1:m.ids.length)+1,0)),0);
}
export function contourRules(lines,edges,segments,receiver,anchor){
  if(!edges.some(e=>e.masks.length))return [];
  const inc=incidences(segments,receiver,anchor),rules=[];
  const initial=size(edges);
  function prepare(box,side){
    const parents=rules.filter(r=>!r.guard && r.box[0]<=box[0] && r.box[1]<=box[1] && r.box[2]>=box[2] && r.box[3]>=box[3]);
    const parent=parents.reduce((a,b)=>a.cost<b.cost?a:b,{edges,cost:initial});
    if(parent.edges.every(e=>e.arcs))return parent;
    const [u,v,U,V]=box,x=(u+U)/2,y=(v+V)/2;
    // The WGSL selector reads float32 bounds. Include rounding of those
    // bounds in the proof domain, also at the material chart perimeter.
    const rx=(U-u)/2+2e-7,ry=(V-v)/2+2e-7;
    const bounded=lines.map(l=>support(l,x,y,rx,ry,side));
    const project=inc.projectedBox(x,y,rx,ry);
    const reduced=parent.edges.map(e=>e.arcs?e:edgeRule(e,bounded,inc,x,y,rx,ry,project));
    const cost=size(reduced);
    if(cost<parent.cost*.8){
      const guard=side && [...side,4e-6*side.reduce((sum,x)=>sum+Math.abs(x),0)];
      const rule={box,edges:reduced,cost,guard};
      rules.push(rule);return rule;
    }
    return parent;
  }
  prepare([0,0,1,1]);
  // Perspective half-plane at each aperture corner, and the face-orientation
  // guards of a convex occluder, are affine on the receiver. Use their
  // crossings to propose material bands. Bounds above certify the whole box,
  // including oblique changes which miss either axis through the witness.
  const events=[];
  for(const {c,guards} of lines){
    events.push(...guards);
    for(const [u,v] of [[0,0],[1,0],[0,1],[1,1]])
      events.push([1,2,0].map(i=>c[i][0]*u+c[i][1]*v+c[i][2]));
  }
  function crossings(axis,fixed){
    const values=[0,1];
    for(const law of events){
      const t=-(law[2]+fixed*law[1-axis])/law[axis];
      if(t>0 && t<1)values.push(t);
    }
    values.sort((a,b)=>a-b);
    return values.filter((v,i)=>!i || v-values[i-1]>1e-7 || v===1);
  }
  const axes=[crossings(0,.5),crossings(1,.5)];
  const axis=axes[1].length>=axes[0].length?1:0;
  const cuts=axes[axis],bands=Math.min(cuts.length-1,edges.length>32?6:3);
  function around(x,y){
    const radius=(pos,list)=>Math.min(...list.map(z=>Math.abs(z-pos)).filter(d=>d>1e-7));
    const rx=radius(x,crossings(0,y)),ry=radius(y,crossings(1,x));
    if(!(rx>0 && ry>0))return;
    const box=(u,v)=>[Math.max(0,x-u*rx),Math.max(0,y-v*ry),Math.min(1,x+u*rx),Math.min(1,y+v*ry)];
    const outer=prepare(box(1,1));
    if(outer.edges.every(e=>e.arcs))return;
    const candidates=new Map();
    for(const e of outer.edges){
      if(e.arcs)continue;
      for(const id of [e.id,...e.own,...e.masks.flatMap(m=>m.ids)]){
        for(const g of lines[id].guards){
          const [a,b,k]=g,z=k+a*x+b*y;
          if(Math.abs(z)>Math.abs(a)*rx+Math.abs(b)*ry)continue;
          const law=(a||b||k)<0?g.map(v=>-v):g,key=law.join(',');
          const hit=candidates.get(key)??{law,count:0};
          hit.count++;candidates.set(key,hit);
        }
      }
    }
    const event=[...candidates.values()].sort((a,b)=>b.count-a.count)[0];
    if(event){
      prepare(box(1,1),event.law);
      prepare(box(1,1),event.law.map(v=>-v));
    }
    prepare(box(.5,.5));
  }
  const broad=[];
  for(let i=0;i<bands;i++){
    const low=cuts[Math.round(i*(cuts.length-1)/bands)],high=cuts[Math.round((i+1)*(cuts.length-1)/bands)];
    const box=[0,0,1,1];box[axis]=low;box[axis+2]=high;
    if(bands>1)broad.push({box,rule:prepare(box)});
    const mid=(low+high)/2;
    around(axis===1?.5:mid,axis===1?mid:.5);
  }
  around(.5,.5);
  // A broad band may still contain many different end silhouettes. Refine
  // its most expensive remaining contour program at material-space events
  // on the other axis. Use each resulting strip's own face/corner crossings.
  if(edges.length>=48 && broad.length){
    const {box,rule}=broad.reduce((a,b)=>a.rule.cost>=b.rule.cost?a:b);
    if(rule.cost>8*edges.length){
      const other=1-axis,mid=(box[axis]+box[axis+2])/2,across=crossings(other,mid);
      const columns=Math.min(4,across.length-1);
      for(let i=0;i<columns;i++){
        const low=across[Math.round(i*(across.length-1)/columns)],high=across[Math.round((i+1)*(across.length-1)/columns)];
        const strip=box.slice();strip[other]=low;strip[other+2]=high;
        const split=[box[axis],...crossings(axis,(low+high)/2).filter(v=>v>box[axis]+1e-7 && v<box[axis+2]-1e-7),box[axis+2]];
        // Limit directory and proof growth. Spend the extra proof on the
        // largest uninterrupted physical intervals of this strip.
        const intervals=split.slice(1).map((v,j)=>[split[j],v]).sort((a,b)=>(b[1]-b[0])-(a[1]-a[0]));
        const selected=intervals.slice(0,2).sort((a,b)=>a[0]-b[0]);
        // A moving finite end can introduce a crossing inside a wide light
        // region. Try the largest uncovered span as a single rule, allowing
        // endpoints that change inside it to retain their exact expression.
        const gaps=[];let cursor=box[axis];
        for(const [a,b] of selected){if(a>cursor)gaps.push([cursor,a]);cursor=b;}
        if(cursor<box[axis+2])gaps.push([cursor,box[axis+2]]);
        const gap=gaps.sort((a,b)=>(b[1]-b[0])-(a[1]-a[0]))[0];
        if(gap && gap[1]-gap[0]>.15*(box[axis+2]-box[axis]))selected.push(gap);
        for(const [start,end] of selected){
          const cell=strip.slice();cell[axis]=start;cell[axis+2]=end;
          prepare(cell);
        }
      }
    }
  }
  // Near a pair of closely spaced aperture events the finite end may
  // change twice while the other slats keep their physical vertices. Try
  // sharing those common edges across *both* events on the largest costly
  // bands. The ordinary interval expression covers unresolved intersections.
  if(edges.length>=48){
    const benefit=({box,rule})=>(box[axis+2]-box[axis])*rule.cost;
    for(const {box,rule} of broad.slice().sort((a,b)=>benefit(b)-benefit(a)).slice(0,2)){
      if(rule.cost<8*edges.length)continue;
      const inside=cuts.filter(t=>t>=box[axis] && t<=box[axis+2]);
      if(inside.length<4)continue;
      let close=0;
      for(let i=1;i+1<inside.length;i++)if(inside[i+1]-inside[i]<inside[close+1]-inside[close])close=i;
      const a=inside[close],b=inside[close+1],other=1-axis;
      const across=crossings(other,(a+b)/2),left=across.filter(t=>t<.5).at(-1),right=across.find(t=>t>.5);
      const cell=box.slice();cell[other]=(.5+left)/2;cell[other+2]=(.5+right)/2;
      cell[axis]=close?(inside[close-1]+a)/2:a;
      cell[axis+2]=close+2<inside.length?(inside[close+2]+b)/2:b;
      prepare(cell);
    }
  }
  return rules.sort((a,b)=>a.cost-b.cost);
}
