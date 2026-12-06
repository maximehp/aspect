import {prepareRoundAperture,packRoundAperture,roundProgramAt,roundFraction} from './round-aperture.js';
import {terminalBeam} from './terminal-beam.js';
import {centroidTransmission,encloseWindow,innerRoundedHull} from './receiver-family.js';
import {enclosedPoint} from './glazed-enclosures.js';
import {curvedReceiverWindow,receiverBounds} from './curved-receiver-window.js';
import {strictConvexSheet,convexSourceWindow,convexWindowFraction} from './convex-source-window.js';
// The chart coordinate q lies on a finite rectangle (the lamp or its opening).
// A physical edge AB accepts a ray P->Q by the sign of (B-A)x(P-A) . (Q-A).
// This is separately affine in both receiver and aperture coordinates. Bounds
// at their vertices therefore certify exclusions for the entire receiver.
import {along,plus,minus,times,cross,dot,unit} from './region-geometry.js';
import {roundedShadowKey,roundedShadows} from './rounded-shadow.js';
import {rectVertices} from '../sheet-geometry.js';
import {prepareArcPolynomials,arcPolynomial,arcWeight} from './receiver-arc-polynomial.js';
import {supplyRegions,containsSupply} from './receiver-supply-regions.js';
import {contourRules} from './receiver-contour-rules.js';
import {materialPage} from './material-pages.js';

import {pencilEnvelope,outsideEnvelope} from './pencil-envelope.js';
const square=[[0,0],[1,0],[1,1],[0,1]];
const value=(l,q)=>l[2]+l[0]*q[0]+l[1]*q[1];
function clip(poly,l){
  const out=[];
  for(let i=0;i<poly.length;i++){
    const a=poly[i],b=poly[(i+1)%poly.length],u=value(l,a),v=value(l,b);
    if(u>=0)out.push(a);
    if((u<0)!==(v<0))out.push(along(a,minus(b,a),u/(u-v)));
  }
  return out;
}
const span=(s,n,a)=>s.map(p=>dot(n,minus(p,a)));
function covered(body,screens,receiver){
  return screens.some(s=>{
    if(s===body || s.r)return false;
    const a=span(receiver.v,s.n,s.c),b=span(body.vertices,s.n,s.c);
    if(!(Math.max(...a)<-1e-7 && Math.min(...b)>=0 || Math.min(...a)>1e-7 && Math.max(...b)<=0))return false;
    if(b.every(h=>h===0) && s.i>body.i)return false;
    return s.sides.every((n,i)=>[...receiver.v,...body.vertices].every(p=>dot(n,minus(p,s.v[i]))>=0));
  });
}
const size=s=>Math.hypot(...cross(minus(s.v[1],s.v[0]),minus(s.v[3],s.v[0])));
function darkSource(receiver,n,lamp){
  // Check the extremal vertices of the two physical half-space tests.
  const R=receiver.v;
  return R.every(p=>dot(lamp.n,minus(p,lamp.c))<=0) ||
    lamp.v.every(q=>R.every(p=>dot(n,minus(q,p))<=0));
}
const emptyWindow=(receiver,n,lamp)=>({anchor:lamp,receiver,lamp,n,sense:1,edges:[],lines:[],blockers:[]});
const windowSurface=s=>!s.r && ((s.kind===0 && s.nd===1) || (s.kind===2 && s.nd>1));
export function receiverWindow(receiver,n,lamp,gate,shapes,bank,work={},escape,reuse){
  const domain=square;
  if(!windowSurface(receiver) || (!gate && !escape && !work.bare) || gate?.r || lamp.r)return;
  const R=receiver.v;
  // Extrema of each plane distance occur at a rectangle vertex. A source
  // wholly below this material horizon (or facing away everywhere) is dark.
  if(darkSource(receiver,n,lamp))return emptyWindow(receiver,n,lamp);
  if(gate && R.every(p=>dot(gate.n,minus(p,gate.c))===0) &&
    gate.sides.some((normal,i)=>R.every(p=>work.largeWindow?dot(normal,minus(p,gate.v[i]))<=0:dot(normal,minus(p,gate.v[i]))<0)))return emptyWindow(receiver,n,lamp);
  if(R.some(p=>dot(lamp.n,minus(p,lamp.c))<=0))return;
  const orientation=gate && Math.sign(dot(gate.n,minus(receiver.c,gate.c)));
  const heights=gate && R.map(p=>orientation*dot(gate.n,minus(p,gate.c)));
  if(gate && (!orientation || heights.some(v=>v<0) ||
     lamp.v.some(p=>orientation*dot(gate.n,minus(p,gate.c))>=0)))return;
  // At a shared supporting plane the gate chart is singular. When the
  // whole touching edge lies strictly beyond a finite side of the opening,
  // its solid angle tends to zero. The four oriented gate lines on the
  // emitter rectangle continue to describe the same aperture up to that edge.
  const touching=gate?R.filter((_,i)=>heights[i]===0):[];
  if(touching.length && !gate.sides.some((side,k)=>touching.every(p=>dot(side,minus(p,gate.v[k])) < -1e-6)))return;
  const anchor=!gate || touching.length || size(lamp)/dot(minus(lamp.c,receiver.c),minus(lamp.c,receiver.c)) <
    size(gate)/dot(minus(gate.c,receiver.c),minus(gate.c,receiver.c))?lamp:gate;
  const a=anchor.v[0],u=minus(anchor.v[1],a),v=minus(anchor.v[3],a);
  const tolerance=64*Number.EPSILON*(1+Math.max(...anchor.v.flat().map(Math.abs)));
  if(anchor.v[2].some((x,k)=>Math.abs(x-(a[k]+u[k]+v[k]))>tolerance))return;
  const Q=[a,plus(a,u),plus(a,v)],sense=Math.sign(dot(cross(u,v),minus(a,receiver.c)));
  const other=anchor===gate?lamp:gate;
  const lines=[],indices=new Map();
  function line(fn,guards=[]){
    const rows=R.map(p=>{const z=fn(p,Q[0]);return [fn(p,Q[1])-z,fn(p,Q[2])-z,z];});
    const scale=Math.max(...rows.flat().map(Math.abs));if(!scale)return null;
    const c=rows.map(r=>r.map(x=>x/scale)),k=[...c.flat(),...guards.flat()].join('/');
    if(indices.has(k))return indices.get(k);
    const id=lines.length;indices.set(k,id);
    const extrema=[0,1,2].map(j=>c.map(r=>r[j]));
    const low=extrema.map(vals=>Math.min(...vals)-1e-11),high=extrema.map(vals=>Math.max(...vals)+1e-11);
    lines.push({c:[c[0],minus(c[1],c[0]),minus(c[3],c[0])],guards,corners:c,edgeLow:low,edgeHigh:high,
      high:guards.length?high.map((v,k)=>Math.max(v,Number(k===2))):high,
      low:guards.length?low.map((v,k)=>Math.min(v,Number(k===2))):low});
    return id;
  }
  const edge=(a,b,sign,guards,bodyEdges,collar)=>{
    const e=minus(b,a),id=line((p,q)=>sign*dot(cross(e,minus(p,a)),minus(q,a)),guards);
    if(id!==null){
      const segment={a,b,sign,collar};
      lines[id].segment=segment;
      // Several bodies can have the same infinite support. Only the
      // owning hull supplies the finite extent of this silhouette edge.
      if(bodyEdges)bodyEdges.set(id,bodyEdges.has(id)?null:segment);
    }
    return id;
  };
  function sheet(s){
    const d=span(R,s.n,s.c),min=Math.min(...d),max=Math.max(...d);
    if(!min && !max)return [];
    if(min<0 && max>0)return null;
    const sign=min+max>0?-1:1;
    return s.v.map((a,i)=>edge(a,s.v[(i+1)%4],sign));
  }
  const fixed=[[1,0,0],[-1,0,1],[0,1,0],[0,-1,1]];
  const base=fixed.map((r,i)=>{lines.push({c:[r,[0,0,0],[0,0,0]],low:r,high:r});return i;});
  const aperture=other?sheet(other):[];if(!aperture)return;
  const horizon=line((p,q)=>dot(n,minus(q,p)));
  if(escape)aperture.push(line((p,q)=>escape.sign*(q[escape.axis]-p[escape.axis])));
  const constraints=[...base,...aperture,horizon].filter(i=>i!==null);
  const restrict=(poly,id)=>clip(poly,lines[id].high);
  const outer=(poly,ids)=>ids.reduce(restrict,poly);
  const limits=outer(square,constraints);
  const closed={lines:[],edges:[],anchor,sense,blockers:[],receiver,lamp,gate,n};
  if(!limits.length)return closed;
  const cones=gate && [[...R,...gate.v],[...gate.v,...lamp.v],[...R,...lamp.v]].map(pencilEnvelope);
  const far=gate && Math.max(...span(lamp.v,gate.n,gate.c).map(x=>-orientation*x));
  const bareCone=work.bare && pencilEnvelope([...R,...lamp.v]);
  const candidates=escape?[]:shapes.filter(b=>b.i!==receiver.i && b!==lamp && b!==gate &&
    (gate?!(bank[4*(gate.gateTable+b.i)]>0) && b.vertices.some(q=>-orientation*dot(gate.n,minus(q,gate.c))<far) &&
       !outsideEnvelope(b,cones[2]) && (!outsideEnvelope(b,cones[0]) || !outsideEnvelope(b,cones[1])):!outsideEnvelope(b,bareCone)) &&
    b.vertices.some(q=>dot(n,minus(q,receiver.c))>0) &&
    b.vertices.some(q=>dot(lamp.n,minus(q,lamp.c))>0));
  const dependencies=[receiver.i,lamp.i,gate?.i,...candidates.map(b=>b.i)];
  function matches(ids,old){
    return old?.length===ids.length && ids.every((id,i)=>id===old[i] && reuse.unchanged[id]) &&
      n.every((x,k)=>x===reuse.window.n[k]) &&
      (reuse.window.rules??[]).every(r=>!r.polynomial ||
        r.polynomial.bound*Math.max(1,...lamp.emission)<2e-8);
  }
  if(reuse)reuse.inputs=dependencies;
  if(reuse?.window && matches(dependencies,reuse.priorInputs))return reuse.window;
  const groups=[{ids:constraints,poly:limits,id:-1}];
  for(const b of candidates){
    if(covered(b,candidates,receiver))continue;
    let ids,bodyEdges;
    if(b.r>0){
      if(!work.largeWindow || dot(lamp.n,minus(b.c,lamp.c))<=b.r+1e-6){
        work.windowDecline='sphere '+b.i;return;
      }
      // The emitter plane is beyond the complete ball. A positive line
      // through its silhouette therefore crosses the ball before the lamp.
      // Cone edges depend on P. An unconstrained interval prevents any
      // affine exclusion from dropping one during construction.
      const ids=Array.from({length:24},(_,arc)=>{
        const id=lines.length;
        lines.push({ball:b,arc,low:[0,0,-1],high:[0,0,1]});return id;
      });
      groups.push({ids,poly:limits,id:b.i,cyclic:true});continue;
    }
    let vertices=b.v;
    if(b.vertices.some(q=>dot(lamp.n,minus(q,lamp.c))< -1e-7)){
      if(!work.largeWindow || b.r){work.windowDecline='intersected emitter';return;}
      // A vertex beyond the source plane cannot interrupt a finite ray.
      vertices=[];
      for(const [i,p] of b.v.entries()){
        const q=b.v[(i+1)%b.v.length],a=dot(lamp.n,minus(p,lamp.c)),c=dot(lamp.n,minus(q,lamp.c));
        if(a>=0)vertices.push(p);
        if((a<0)!==(c<0))vertices.push(along(p,minus(q,p),a/(a-c)));
      }
      if(vertices.length<3)continue;
    }
    if(b.r===0){
      const d=span(R,b.n,b.c),lo=Math.min(...d),hi=Math.max(...d);
      for(const side of [-1,1]){
        if(side>0?hi<=1e-11:lo>=-1e-11)continue;
        const ids=vertices.map((a,i)=>edge(a,vertices[(i+1)%vertices.length],-side)).filter(i=>i!==null);
        if(side>0?lo<=1e-11:hi>=-1e-11){
          // A coplanar launch has no positive-distance crossing of this sheet.
          const plane=[d[1]-d[0],d[3]-d[0],d[0]].map(x=>-side*x);
          plane[2]+=1e-11;ids.push(line(()=>-1,[plane]));
        }
        const poly=outer(limits,ids);
        if(poly.length)groups.push({ids,poly,id:b.i,cyclic:vertices===b.v && strictConvexSheet(b) && ids.length===b.v.length && (lo>1e-6 || hi< -1e-6)});
      }
      continue;
    }else{
      const planes=b.faces.map(f=>{
        const d=R.map(p=>dot(f.slice(0,3),p)-f[3]),law=[d[1]-d[0],d[3]-d[0],d[0]];
        const values=domain.map(q=>value(law,q));
        return {law,lo:Math.min(...values),hi:Math.max(...values)};
      });
      ids=[];bodyEdges=new Map();
      for(const e of b.edges)for(const sign of [1,-1]){
        const inner=planes[sign>0?e.right:e.left],outer=planes[sign>0?e.left:e.right];
        if(inner.hi<=0 || outer.lo>0)continue;
        const guards=[];
        if(inner.lo<=0)guards.push(inner.law);
        if(outer.hi>0)guards.push(outer.law.map(x=>-x));
        const collar=4e-6*(1+Math.max(...[inner,outer].map(f=>f.law.reduce((s,v)=>s+Math.abs(v),0))));
        // At coplanarity several hull edges can have the same projected
        // support. An unguarded, nearly coplanar face retains its tie rule.
        const guarded=(inner.lo>collar || inner.lo<=0) && (outer.hi< -collar || outer.hi>0);
        const id=edge(e.a,e.b,sign,guards,bodyEdges,guards.length?collar:0);
        if(work.largeWindow && !guarded && id!==null)bodyEdges.set(id,null);
        ids.push(id);
      }
    }
    ids=ids.filter(i=>i!==null);if(!ids.length){work.windowDecline='no hull support '+b.i;return;}
    const poly=outer(limits,ids);if(!poly.length)continue;
    groups.push({ids,poly,id:b.i,bodyEdges});
  }
  if(work.largeWindow)return convexSourceWindow(lines,groups,receiver,n,lamp,gate,anchor,sense,work,work.enclosureOnly?undefined:shapes);
  const supports=[receiver.i,lamp.i,gate?.i,...groups.slice(1).map(g=>g.id)];
  if(reuse?.window && matches(supports,reuse.window.supports))return reuse.window;
  // Each exposed edge is the difference of scalar intervals. Compile its
  // possible endpoint constraints and overlapping masks in scene space.
  const edges=[];
  // At each aperture vertex the signed support is affine on the receiver.
  // Keeping the coefficients from each corner together bounds its range
  // more tightly than minimizing its three coefficients independently.
  const always=(i,poly)=>poly.every(q=>(lines[i].corners??[lines[i].low]).every(row=>value(row,q)>1e-9));
  for(const [g,group] of groups.entries())for(const id of new Set(group.ids)){
    if(g && constraints.includes(id))continue;
    const axis=lines[id],poly=clip(clip(group.poly,axis.edgeHigh??axis.high),(axis.edgeLow??axis.low).map(x=>-x));if(!poly.length)continue;
    const own=[...new Set([...constraints,...group.ids])].filter(i=>i!==id && !always(i,poly));
    const masks=[];let buried=false;
    for(let h=1;h<groups.length;h++){
      if(h===g)continue;
      const ids=groups[h].ids,overlap=outer(poly,ids);
      if(!overlap.length)continue;
      // Drop each halfspace only after bounding the footprint allowed by
      // the constraints that remain. This also handles redundant pairs.
      const active=ids.filter(i=>!always(i,poly));
      for(let k=active.length-1;k>=0;k--){
        if(!always(active[k],overlap))continue;
        const remaining=active.filter((_,j)=>j!==k);
        if(always(active[k],outer(poly,remaining)))active.splice(k,1);
      }
      if(!active.length){buried=true;break;}
      masks.push({ids:active,index:h});
    }
    if(!buried)edges.push({id,own,masks,g,exclude:own.map(i=>g && constraints.includes(i) || i<id)});
  }
  const used=[...new Set(edges.flatMap(e=>[e.id,...e.own,...e.masks.flatMap(m=>m.ids)]))];
  if(used.length>384 || edges.some(e=>e.masks.length>32)){work.windowDecline='interval capacity '+used.length+'/'+Math.max(...edges.map(e=>e.masks.length));return;}
  const remap=new Map(used.map((id,i)=>[id,i]));
  for(const e of edges){e.id=remap.get(e.id);e.own=e.own.map(i=>remap.get(i));for(const m of e.masks)m.ids=m.ids.map(i=>remap.get(i));}
  // A silhouette edge of a convex hull in front of the receiver runs
  // between the projections of its two world vertices. At grazing incidence
  // two neighboring supports become nearly parallel. Keep the vertex itself
  // as the endpoint operand, including in unresolved mask-union programs.
  const vertices=[],worldVertices=[],vertexIds=new Map(),normal=cross(u,v),area2=dot(normal,normal);
  const dual=[cross(v,normal),cross(normal,u)].map(t=>times(t,1/area2));
  function vertexId(vertex){
    const key=vertex.join(',');
    if(!vertexIds.has(key)){
      const corners=R.map(p=>{
        const d=minus(vertex,p),den=dot(normal,d),height=dot(normal,minus(a,p));
        return [...dual.map(axis=>den*dot(minus(p,a),axis)+height*dot(d,axis)),den];
      });
      const scale=Math.max(...corners.flat().map(Math.abs));
      const rows=corners.map(s=>times(s,1/scale));
      vertexIds.set(key,vertices.length);worldVertices.push(vertex);vertices.push([rows[0],minus(rows[1],rows[0]),minus(rows[3],rows[0])]);
    }
    return vertexIds.get(key);
  }
  const front=new Set(groups.filter(({id})=>{
    const s=shapes[id];if(!s?.authoredHull)return false;
    const near=Math.min(...s.vertices.map(p=>sense*dot(normal,minus(p,a))));
    return R.every(p=>near-sense*dot(normal,minus(p,a))>1e-8*Math.sqrt(area2));
  }).map(g=>g.id));
  const exterior=new Set(constraints.map(id=>remap.get(id)));
  for(const e of edges){
    if(!front.has(groups[e.g].id))continue;
    const segment=groups[e.g].bodyEdges?.get(used[e.id]);
    if(!segment)continue;
    const ends=[segment.a,segment.b],keys=ends.map(v=>v.join(','));
    e.vertices=ends.map(vertexId);e.exterior=exterior;e.corners=new Map();
    for(const id of e.own){
      const other=lines[used[id]].segment;if(!other)continue;
      const i=keys.findIndex(k=>other.a.join(',')===k || other.b.join(',')===k);
      if(i>=0)e.corners.set(id,e.vertices[i]);
    }
  }
  const operands=used.map(i=>({c:lines[i].c,guards:lines[i].guards??[],ball:lines[i].ball,arc:lines[i].arc}));
  const proofStart=performance.now();
  const rules=contourRules(operands,edges,used.map(i=>lines[i].segment),receiver,anchor);
  const w={anchor,receiver,n,lamp,gate,escape,sense,supports,lines:operands,vertices,rules,
    contourMs:performance.now()-proofStart,edges,blockers:groups.slice(1).map(g=>g.id)};
  function litPencil(rule,arcs,bound){
    const [x,y,X,Y]=rule.box.map((v,k)=>v+(k<2?-2e-7:2e-7)),uv=[[x,y],[X,y],[x,Y],[X,Y]];
    const eyes=uv.map(([s,t])=>along(along(R[0],minus(R[1],R[0]),s),minus(R[3],R[0]),t));
    const center=times(plus(eyes[0],eyes[3]),.5);
    // Preserve a finite open pencil of positive light over the entire rule.
    // A negative active half-plane excludes each possible obstructing body.
    const rows=lines.map(l=>{
      const active=(l.guards??[]).every(g=>rule.guard && g.every((z,i)=>z===rule.guard[i]) ||
        uv.every(p=>value(g,p)>2e-7*(1+g.reduce((n,x)=>n+Math.abs(x),0))));
      return {active,rows:uv.map(([s,t])=>along(along(l.c[0],l.c[1],s),l.c[2],t))};
    });
    for(const arc of arcs){
      const M=times(plus(arc.A,arc.B),.5),d=minus(M,center);
      const q=minus(along(center,d,dot(normal,minus(a,center))/dot(normal,d)),a);
      const chart=dual.map(axis=>dot(axis,q));
      const c=operands[arc.line].c,l=along(along(c[0],c[1],(x+X)/2),c[2],(y+Y)/2);
      const length=Math.hypot(l[0],l[1]);if(!length)continue;
      for(const step of [.02,.05,.008,.002]){
        const q=chart.map((z,k)=>z-step*l[k]/length),h=step/4;
        const corners=[-1,1].flatMap(i=>[-1,1].map(j=>[q[0]+h*i,q[1]+h*j]));
        const side=(id,sign)=>rows[id].rows.every(row=>corners.every(c=>sign*value(row,c)>1e-8));
        if(!constraints.every(id=>side(id,1)) ||
           !groups.slice(1).every(group=>group.ids.some(id=>rows[id].active && side(id,-1))))continue;
        const rays=corners.flatMap(([s,t])=>eyes.map(p=>minus(along(along(a,u,s),v,t),p)));
        const minN=Math.min(...rays.map(d=>dot(n,d))),minA=Math.min(...rays.map(d=>Math.abs(dot(anchor.n,d))));
        const far=Math.max(...rays.map(d=>Math.hypot(...d)));
        const lower=.999999*(2*h)**2*Math.sqrt(area2)*minN*minA/(Math.PI*far**4);
        if(lower>4*bound)return {q,h,lower};
      }
    }
  }
  // Check whether the entire anchor rectangle is exposed. A named corner
  // must lie on its endpoint support identically in the receiver variables.
  const ids=base.map(i=>remap.get(i));
  for(const r of rules){
    const exposed=r.edges.filter(e=>e.arcs?.length!==0);
    r.dark=!exposed.length;
    r.clear=exposed.length===4 && exposed.every(e=>{
      const i=ids.indexOf(e.id);
      if(i<0 || e.g || e.arcs?.length!==1)return false;
      const ends=[[3,0],[1,2],[0,1],[2,3]][i];
      return e.arcs[0].every((id,k)=>{
        const corner=square[ends[k]];
        if(id>=0)return operands[id].c.every(row=>value(row,corner)===0);
        const l=fixed[i],t=Math.abs(l[0])>Math.abs(l[1])?-Math.sign(l[0])*corner[1]:Math.sign(l[1])*corner[0];
        return t===(id===-1?-1:1);
      });
    });
  }
  const arcStart=performance.now();
  // A diffuse angular polynomial depends on the surface normal. Glossy
  // responses retain their named endpoints for the actual viewing kernel.
  if(receiver.nd===1)prepareArcPolynomials(w,worldVertices,litPencil);
  if(edges.length && edges.length<48 && groups.length>1){
    const supply=supplyRegions(lines,constraints.filter(i=>!base.includes(i)),groups.slice(1));
    w.rules.unshift(...supply);
  }
  // Store the live affine supports of a material expression. Projected
  // physical vertices and fixed parameter endpoints do not read a line.
  function liveSupports(entries){
    const live=new Set();
    for(const e of entries){
      if(e.arcs?.length===0)continue;
      live.add(e.id);
      const named=id=>{if(id>=0 && !e.corners?.has(id))live.add(id);};
      if(e.arcs){for(const pair of e.arcs)pair.forEach(named);continue;}
      if(e.ends)e.ends.forEach(named);
      else for(const id of e.own)if(!e.vertices || e.exterior.has(id))live.add(id);
      for(const mask of e.masks){
        if(mask.ends)mask.ends.forEach(named);else for(const id of mask.ids)live.add(id);
      }
    }
    return live.size<operands.length*.75?[...live].sort((a,b)=>a-b):undefined;
  }
  for(const rule of w.rules){
    if(rule.clear || rule.dark)continue;
    rule.supports=liveSupports(rule.polynomial?.remaining??rule.edges);
    if(rule.polynomial)rule.collarSupports=liveSupports(rule.edges);
  }
  w.arcMs=performance.now()-arcStart;return w;
}

// Bare light cannot enter a sealed enclosure. At an unsealed chart boundary,
// an outward ray can leave immediately. Preserve that lower-dimensional
// contribution when all other geometry is on the interior side of the plane.
function escapeWindow(s,n,lamp,shapes,bank,boxes){
  const empty={anchor:lamp,receiver:s,lamp,n,sense:1,edges:[],lines:[],blockers:[]};
  for(const b of boxes??[]){
    if(s.v.some(p=>p.some((x,k)=>x<b.lo[k] || x>b.hi[k] ||
      [b.lo[k],b.hi[k]].some(bound=>x!==bound && Math.fround(x)===bound))))continue;
    const exits=[];
    for(let k=0;k<3;k++)for(const sign of [-1,1]){
      const coord=(sign<0?b.lo:b.hi)[k],closed=(sign<0?b.low:b.high)&(1<<k);
      if(closed || n[k]===-sign || !s.v.some(p=>p[k]===coord) || !lamp.v.some(p=>sign*(p[k]-coord)>0))continue;
      exits.push({axis:k,sign,coord});
    }
    if(!exits.length)return empty;
    if(exits.length!==1)continue;
    const e=exits[0];
    if(shapes.some(body=>body!==lamp && e.sign*((e.sign<0?body.lo:body.hi)[e.axis]-e.coord)>0))continue;
    return receiverWindow(s,n,lamp,null,shapes,bank,{},e);
  }
}

function arcValue(x,y,reference,n){
  const dy=minus(y,x),normal=cross(x,dy),sin=Math.hypot(...normal),cos=dot(x,y);
  const factor=cos>0 && sin<.01?sin*sin*(1/6+3*sin*sin/40):Math.atan2(sin,cos)/(sin||1)-1;
  return dot(n,plus(cross(minus(x,reference),dy),times(normal,factor)));
}

export function windowFraction(field,p,work={}){
  const rounded=roundProgramAt(field.round,p,work);
  if(rounded)return roundFraction(rounded,p,work);
  if(field.convex)return convexWindowFraction(field,p,work);
  if(field.escape && p[field.escape.axis]!==field.escape.coord)return 0;
  const {receiver}=field,axes=[1,3].map(i=>minus(receiver.v[i],receiver.v[0]));
  const uv=axes.map(e=>dot(minus(p,receiver.v[0]),e)/dot(e,e));
  const rule=field.rules?.find(r=>{
    const {box,guard}=r;
    return uv[0]>=box[0] && uv[1]>=box[1] && uv[0]<=box[2] && uv[1]<=box[3] &&
      (!guard || value(guard,uv)>=guard[3]) && containsSupply(r,uv);
  });
  if(rule?.dark)return 0;
  if(rule?.clear){
    const directions=field.anchor.v.map(q=>unit(minus(q,p))),center=unit(minus(field.anchor.c,p));
    const sum=directions.reduce((v,a,i)=>v+arcValue(a,directions[(i+1)%4],center,field.n),0);
    work.visibleSegments=(work.visibleSegments??0)+4;
    return Math.max(0,field.sense*sum/(2*Math.PI));
  }
  const law=rule?.polynomial,weight=law?arcWeight(rule,uv):0;
  const live=law && weight!==1?rule.collarSupports:rule?.supports;
  const support=({c,guards})=>guards.some(l=>value(l,uv)<0)?[0,0,1]:along(along(c[0],c[1],uv[0]),c[2],uv[1]);
  const lines=live?new Array(field.lines.length):field.lines.map(support);
  if(live)for(const id of live)lines[id]=support(field.lines[id]);
  const {anchor,n,sense}=field,base=minus(anchor.v[0],p);
  const u=minus(anchor.v[1],anchor.v[0]),v=minus(anchor.v[3],anchor.v[0]);
  const reference=unit(minus(anchor.c,p));let total=0;
  work.lineReads=(work.lineReads??0)+(live?.length??lines.length);
  if(law && weight>0)total=weight*arcPolynomial(law,uv);
  const drawing=law && weight>0?law.remaining:(rule?.edges??field.edges);
  const halo=law && weight>0 && weight<1?law.replaced:[];
  for(let ei=0;ei<drawing.length+halo.length;ei++){
    const e=ei<drawing.length?drawing[ei]:halo[ei-drawing.length];
    if(e.arcs && !e.arcs.length)continue;
    const [a,b,c]=lines[e.id],m=Math.max(Math.abs(a),Math.abs(b));if(m<1e-15)continue;
    const start=Math.abs(a)>Math.abs(b)?[-c/a,0]:[0,-c/b],d=[b/m,-a/m];
    const at=t=>{const q=along(start,d,t);return unit(along(along(base,u,q[0]),v,q[1]));};
    function segment(lo,hi){
      if(hi<=lo)return;
      total+=(ei<drawing.length?1:1-weight)*(e.g?-1:1)*arcValue(at(lo),at(hi),reference,n);work.visibleSegments=(work.visibleSegments??0)+1;
    }
    function vertex(index){
      const c=field.vertices[index],q=along(along(c[0],c[1],uv[0]),c[2],uv[1]);
      return Math.abs(a)>Math.abs(b)?-Math.sign(a)*q[1]/q[2]:Math.sign(b)*q[0]/q[2];
    }
    function endpoint(id){
      if(e.corners?.has(id))return vertex(e.corners.get(id));
      if(id<0)return id===-1?-1:1;
      return -value(lines[id],start)/(lines[id][0]*d[0]+lines[id][1]*d[1]);
    }
    if(e.arcs){
      for(const [lo,hi] of e.arcs)segment(endpoint(lo),endpoint(hi));
      continue;
    }
    function limit(it,id,coincident){
      work.intervalTests=(work.intervalTests??0)+1;
      const l=lines[id],v=value(l,start),k=l[0]*d[0]+l[1]*d[1];
      if(Math.abs(k)<1e-12){
        if(v< -1e-12 || Math.abs(v)<=1e-12 && !coincident(l[0]*a+l[1]*b>0))it[1]=it[0];return;
      }
      const hit=-v/k;if(k>0)it[0]=Math.max(it[0],hit);else it[1]=Math.min(it[1],hit);
    }
    let range=[-1,1];
    if(e.ends)range=e.ends.map(endpoint);
    else if(e.vertices){
      const [x,y]=e.vertices.map(vertex);
      range=[Math.max(-1,Math.min(x,y)),Math.min(1,Math.max(x,y))];
    }
    if(!e.ends)for(const [j,id] of e.own.entries()){if(e.vertices && !e.exterior.has(id))continue;limit(range,id,same=>same && !e.exclude[j]);if(range[1]<=range[0])break;}
    if(range[1]<=range[0])continue;
    const holes=[];
    for(const mask of e.masks){
      const it=mask.ends?mask.ends.map(endpoint):range.slice();
      if(!mask.ends)for(const id of mask.ids){
        limit(it,id,same=>e.g===0?same:!same || mask.index<e.g);
        if(it[1]<=it[0])break;
      }
      if(it[1]>it[0])holes.push(it);
    }
    let cursor=range[0];
    for(const [l,h] of e.ordered?holes:holes.sort((a,b)=>a[0]-b[0])){segment(cursor,l);cursor=e.ordered?h:Math.max(cursor,h);}
    segment(cursor,range[1]);
  }
  return Math.max(0,sense*total/(2*Math.PI));
}

// One relocatable expression per aperture. References inside the expression
// are relative to its header, so pose and resident material stores can share it.
function packWindow(w,medium){
  const rows=[];
  function row(...v){rows.push(v);return rows.length-1;}
  function list(values,header){
    const at=row(...header);
    for(let i=0;i<values.length;i+=4)row(...[0,1,2,3].map(k=>values[i+k]??0));
    return at;
  }
  const start=row(w.anchor.i,-8,w.sense,0);
  const directory=row(0,w.lines.length,0,w.edges.length);
  const gas=row(0,medium.length,w.escape?.axis??-1,w.escape?.coord??0);
  rows[directory][0]=rows.length-start;
  for(const {c,guards,ball,arc,worldEdge,horizon,sheetGuard} of w.lines){
    if(horizon || worldEdge || sheetGuard){
      const edge=worldEdge;
      row(...(edge?.a??[0,0,0]),horizon?-1:sheetGuard?-3:-2);
      row(...(edge?.e??[0,0,0]),edge?.sign??0);
      row(...(sheetGuard??edge?.guards[0]??[0,0,0,1]));row(...(edge?.guards[1]??[0,0,0,1]));row(0,0,0,0);
      continue;
    }
    if(ball){
      const angle=(arc+.5)*Math.PI/12;
      row(Math.cos(angle),Math.sin(angle),Math.cos(Math.PI/24),ball.i+1);
      row(0,0,0,arc);row(0,0,0,0);row(0,0,0,0);row(0,0,0,0);continue;
    }
    for(let k=0;k<3;k++)row(...c[k],0);
    row(...(guards?.[0]??[0,0,1]),0);row(...(guards?.[1]??[0,0,1]),0);
  }
  if(w.convex){
    rows[directory][1]=-w.lines.length;
    rows[directory][2]=rows.length;
    const groupRows=w.convex.map(()=>row(0,0,0,0));
    for(const [i,ids] of w.convex.entries())rows[groupRows[i]]=[list(ids,[ids.length,0,0,0]),ids.length,0,0];
    for(const [i,first] of (w.cycles??[]).entries())if(first>=0){
      rows[groupRows[i]][2]=first+1;rows[groupRows[i]][3]=w.convex[i].length;
    }
    // The source chart has four fixed unit-square supports. Certify the
    // packed identities once; old or differently ordered programs still
    // evaluate their original constraints.
    const axes=[[1,0,0],[-1,0,1],[0,1,0],[0,-1,1]];
    if(axes.every((axis,i)=>{
      const l=w.lines[i];return w.convex[0][i]===i && !l?.guards?.length &&
        axis.every((v,k)=>l?.c?.[0][k]===v && l.c[1][k]===0 && l.c[2][k]===0);
    }))rows[groupRows[0]][3]=1;
    for(const [i,ids] of w.convex.entries()){
      const ball=w.lines[ids[0]]?.ball;
      if(w.cycles[i]>=0 && ball && ids.length===24 && ids.every((id,j)=>w.lines[id].ball===ball && w.lines[id].arc===j))
        rows[rows[groupRows[i]][0]][2]=ball.i+1;
    }
    for(const [i,rules] of (w.separations??[]).entries()){
      if(!rules.length)continue;
      rows[rows[groupRows[i]][0]][1]=row(rules.length,0,0,0);
      for(const rule of rules){
        row(rule.other,rule.planes.length,0,0);for(const g of rule.planes)row(...g,0);
      }
    }
    const leafLists=new Map();
    function packState(state){
      if(state.g){
        const at=row(...state.g,state.eps);row(0,0,0,0);
        rows[at+1]=[packState(state.positive),packState(state.negative),0,0];return at;
      }
      if(state.outside)return row(0,-1,0,-1);
      const key=state.ids.join('/');
      if(!leafLists.has(key))leafLists.set(key,list(state.ids,[0,state.ids.length,0,-1]));
      return leafLists.get(key);
    }
    for(const [i,state] of (w.states??[]).entries())if(state)rows[rows[groupRows[i]][0]][3]=packState(state);
    if(w.finite){
      const addresses=w.finite.vertices.map(v=>{const at=rows.length;for(const coeff of v)row(...coeff,0);return at;});
      const lists=new Map();
      function members(ids){
        const key=ids.join('/');if(!lists.has(key))lists.set(key,list(ids,[ids.length,0,0,0]));
        return lists.get(key);
      }
      for(const [id,t] of w.finite.terms){
        const aperture=members(t.aperture);
        const masks=t.buried?-1:members(t.masks.flatMap(m=>[m.group,m.ids?members(m.ids):0]));
        rows[rows[directory][0]+5*id+3][3]=t.collar;
        rows[rows[directory][0]+5*id+4][3]=row(addresses[t.a],addresses[t.b],aperture,masks);
      }
    }
    if(w.enclosures?.length){
      rows[start][3]=rows.length;
      row(w.enclosures.length,0,0,0);
      for(const b of w.enclosures){row(...b.lo,b.low);row(...b.hi,b.high);}
    }
    rows[gas][0]=rows.length;
    for(const m of medium)row(m.base,m.index,0,0);
    if(w.round)rows[gas][2]=-2-packRoundAperture(w.round,rows);
    return Float32Array.from(rows.flat());
  }
  const vertexStart=rows.length;
  for(const coefficients of w.vertices??[])for(const c of coefficients)row(...c,0);
  const lists=new Map(),maskLists=new Map(),arcLists=new Map();
  const roots=new Map();
  const operand=(e,id)=>e.corners?.has(id)?-3-vertexStart-3*e.corners.get(id):id;
  function endpoints(e,pair){
    if(!pair)return 0;
    const ids=pair.map(id=>operand(e,id)),key=ids.join(',');
    if(!roots.has(key))roots.set(key,row(...ids,0,0));
    return roots.get(key);
  }
  function indexList(ids,vertices,ends=0){
    const key=ends+'/'+(vertices?.join(',')??'')+'/'+ids.join(',');
    if(!lists.has(key))lists.set(key,list(ids,[ids.length,vertices?vertexStart+3*vertices[0]:0,vertices?vertexStart+3*vertices[1]:0,ends]));
    return lists.get(key);
  }
  function maskList(e){
    const masks=e.masks,pairs=masks.map(m=>endpoints(e,m.ends));
    const key=Number(!!e.ordered)+'/'+masks.map((m,i)=>m.index+'/'+pairs[i]+'/'+m.ids.join(',')).join('|');
    if(!maskLists.has(key)){
      const at=row(masks.length,Number(!!e.ordered),0,0);
      const headers=masks.map((m,i)=>row(m.index,m.ends?0:m.ids.length,0,pairs[i]));
      for(const [i,m] of masks.entries())if(!m.ends)rows[headers[i]][2]=indexList(m.ids);
      maskLists.set(key,at);
    }
    return maskLists.get(key);
  }
  function edgeDirectory(edges){
    const at=rows.length;
    for(const e of edges)row(e.id,e.g,0,0);
    for(const [i,e] of edges.entries()){
      const header=rows[at+i];
      if(e.arcs){
        const arcs=e.arcs.map(pair=>pair.map(id=>operand(e,id)));
        const key=arcs.join(',');
        if(!arcLists.has(key)){
          arcLists.set(key,rows.length);
          for(let k=0;k<arcs.length;k+=2)row(...arcs[k],...(arcs[k+1]??[0,0]));
        }
        header[2]=-1-e.arcs.length;header[3]=arcLists.get(key);
      }else{
        const own=e.own.flatMap((id,j)=>e.vertices && !e.exterior.has(id)?[]:[e.exclude[j]?-1-id:id]);
        header[2]=indexList(e.ends?[]:own,e.ends?undefined:e.vertices,endpoints(e,e.ends));
        header[3]=maskList(e);
      }
    }
    return at;
  }
  rows[directory][2]=edgeDirectory(w.edges);
  if(w.rules?.length){
    rows[start][3]=row(w.rules.length,1,0,0);
    const records=w.rules.map(({box,guard})=>{row(...box);row(...(guard??[0,0,1,0]));return row(0,0,0,0);});
    for(const [i,r] of w.rules.entries()){
      if(r.facets){
        const at=rows.length;
        for(const g of r.facets)row(...g,0);
        rows[records[i]]=[at,0,r.clear?-2:-3,r.facets.length];continue;
      }
      const law=r.polynomial,edges=(law?law.remaining:r.edges).filter(e=>e.arcs?.length!==0);
      const regular=edges.length;
      if(law)edges.push(...law.replaced);
      const full=r.polynomial?r.collarSupports:r.supports;
      const live=ids=>ids?indexList(ids):0;
      const ordinary=live(r.supports),collar=live(full);
      row(ordinary,r.supports?.length??w.lines.length,collar,full?.length??w.lines.length);
      const dir=edgeDirectory(edges);let address=0;
      if(law){
        address=row(law.mid[0],law.mid[1],(law.degree===5?-1:1)/law.half[0],1/law.half[1]);
        for(let k=0;k<law.coeff.length;k+=4)row(...[0,1,2,3].map(i=>law.coeff[k+i]??0));
      }
      rows[records[i]]=[dir,edges.length,r.clear?-1:address,regular];
    }
  }
  rows[gas][0]=rows.length-start;
  for(const m of medium)row(m.base,m.index,0,0);
  if(w.round)rows[gas][2]=-2-packRoundAperture(w.round,rows);
  const packed=new Float32Array(4*rows.length);
  for(let j=0;j<rows.length;j++)packed.set(rows[j],4*j);
  return packed;
}
export function prepareReceiverWindows(packed,bank,layout,domains,work,authored,previous,limit=Infinity,largeWindows=false,foundation){
  const start=performance.now();
  const authoredHulls=new Map();
  const shapes=packed.map(s=>{
    if(s.r<0 && authored?.rectangles && authored.roundedBoxes){
      const box=authored.roundedBoxes[s.i-authored.rectangles.length];
      if(box && Math.fround(-box.radius)===s.r){
        // An almost edge-on face amplifies independent float32 rounding of
        // its plane and its vertices. Restore their common authored hull
        // only if every operand rounds back to the installed packet.
        const key=roundedShadowKey(box,box.radius),old=previous?.authoredHulls?.get(key)??foundation?.authoredHulls.get(key);
        const hull=old??roundedShadows({...box,fillet:box.radius},[]).full;
        if(old)work.reusedReceiverHulls=(work.reusedReceiverHulls??0)+1;
        else work.builtReceiverHulls=(work.builtReceiverHulls??0)+1;
        if(!hull)return s;
        authoredHulls.set(key,hull);
        const matches=(a,b)=>a.length===b.length && a.every((x,k)=>Math.fround(x)===b[k]);
        const faces=hull.faces.map(f=>[...f.n,f.h]);
        if(faces.length===s.faces.length && faces.every((f,i)=>matches(f,s.faces[i])) &&
           hull.edges.length===s.edges.length && hull.edges.every((e,i)=>{
             const h=s.edges[i];return e.left===h.left && e.right===h.right && matches(e.a,h.a) && matches(e.b,h.b);
           })){
          const vertices=hull.verts;
          return {...s,authoredHull:true,roundedBody:{center:box.center,axes:box.axes,half:box.halfSize,radius:box.radius},faces,vertices,edges:hull.edges,lo:[0,1,2].map(k=>Math.min(...vertices.map(v=>v[k]))),
            hi:[0,1,2].map(k=>Math.max(...vertices.map(v=>v[k])))};
        }
      }
    }
    const rect=authored?.rectangles?.[s.i];if(!rect || s.r)return s;
    const v=rectVertices(rect);
    if(!v.every((p,j)=>p.every((x,k)=>Math.fround(x)===s.v[j][k])))return s;
    return {...s,c:rect.center.slice(),v,vertices:v,lo:[0,1,2].map(k=>Math.min(...v.map(p=>p[k]))),
      hi:[0,1,2].map(k=>Math.max(...v.map(p=>p[k])))};
  });
  const terms=new Map(),overrides=new Map(),sites=new WeakMap();
  // Compare exact operands once per scene edit. The gate-table test and both
  // finite ray envelopes are evaluated on the new scene before reuse.
  const signatures=shapes.map(s=>JSON.stringify([s.i,s.c,s.n,s.r,s.v,s.vertices,s.sides,s.faces,s.edges,s.lo,s.hi,
    s.kind,s.nd,s.emissionOnly,s.mat,s.roundedBody]));
  const unchanged=signatures.map((signature,i)=>signature===previous?.signatures[i]);
  const paths=Array.from({length:layout.paths},(_,j)=>Array.from(bank.subarray(4*(layout.base+j),4*(layout.base+j)+3)));
  const gateMasks=Array.from(new Set(paths.map(path=>path[2]-1).filter(id=>id>=0)),id=>
    shapes.map(s=>bank[4*(shapes[id].gateTable+s.i)]>0));
  const media=Array.from({length:layout.mediumCount},(_,index)=>{
    const base=bank[4*(layout.mediumBase+index)],at=4*base;
    const c=bank.subarray(at,at+3),h=bank.subarray(at+4,at+7),id=bank[at+3],faces=bank[at+11];
    const ids=Array.from({length:faces},(_,k)=>bank[4*(bank[at+7]+k)]);
    const box=id>=0?shapes[id]:faces?{lo:[0,1,2].map(k=>Math.min(...ids.map(i=>shapes[i].lo[k]))),
      hi:[0,1,2].map(k=>Math.max(...ids.map(i=>shapes[i].hi[k])))}:
      {lo:Array.from(c,(x,k)=>x-h[k]),hi:Array.from(c,(x,k)=>x+h[k])};
    return {base,index,lo:box.lo,hi:box.hi,sigma:Array.from(bank.subarray(at+8,at+11)),ambient:id<0 && !faces};
  });
  // These are the packet operands actually consumed by visibility, including
  // medium addresses and enclosure exclusions. Indirect coefficients and RGB
  // can change while the entire relocatable window directory stays valid.
  const topology=JSON.stringify([largeWindows,paths,gateMasks,media,[...(domains?.boxes??[])],[...(domains?.folded??[])]]);
  if(previous?.topology===topology && previous.limit===limit && signatures.length===previous.signatures.length &&
     unchanged.every(Boolean) && previous.errors.every(([id,bound])=>bound*Math.max(1,...shapes[id].emission)<2e-8)){
    Object.assign(work,{receiverWindowTerms:previous.terms.size,receiverWindowSides:previous.complete.size,
      receiverWindowBytes:previous.bytes,reusedWindowGeometry:previous.terms.size,receiverWindowMs:performance.now()-start});
    return previous;
  }
  let bytes=0;
  for(const s of shapes){
    if(largeWindows && s.r<0 && s.kind===0 && s.nd===1 && !s.emissionOnly){
      for(const [j,[id,fold,portal]] of paths.entries()){
        if(fold>=0)continue;
        const lamp=shapes[id],gate=shapes[portal-1],cone=pencilEnvelope([...receiverBounds(s),lamp.c]);
        const medium=media.filter(m=>!outsideEnvelope(m,cone)).map(({base,index})=>({base,index}));
        for(const side of [0,1]){
          const w=curvedReceiverWindow(s,side,lamp,gate,shapes,work);if(!w)continue;
          const data=packWindow(w,medium),key=(s.i*layout.paths+j)*2+side;
          terms.set(key,{w,j,data});bytes+=data.byteLength;
          work.curvedWindowTerms=(work.curvedWindowTerms??0)+1;
        }
      }
      continue;
    }
    // The dual axes below apply to rectangular, orthogonal surface charts.
    if(!windowSurface(s) || s.emissionOnly)continue;
    const axes=[1,3].map(j=>minus(s.v[j],s.v[0]));
    if(dot(...axes)!==0 || s.v[2].some((v,k)=>Math.abs(v-(s.v[1][k]+axes[1][k]))>1e-12))continue;
    for(let j=0;j<layout.paths;j++){
      const at=4*(layout.base+j),lamp=shapes[bank[at]],gate=shapes[bank[at+2]-1];
      if(bank[at+1]>=0)continue;
      const medium=[];
      const cone=pencilEnvelope([...s.v,lamp.c]);
      for(const m of media)if(!outsideEnvelope(m,cone))medium.push({base:m.base,index:m.index});
      for(const side of [0,1]){
        const key=(s.i*layout.paths+j)*2+side,old=previous?.terms.get(key),n=times(s.n,1-2*side);
        const retained=foundation?.terms.get(key);
        if(retained){terms.set(key,retained);bytes+=retained.data.byteLength;continue;}
        const reuse={window:old?.w,priorInputs:old?.inputs,unchanged};
        const diagnostic=work.receiverWindowDeclines?{}:undefined;
        let w=darkSource(s,n,lamp)?emptyWindow(s,n,lamp):gate?receiverWindow(s,n,lamp,gate,shapes,bank,diagnostic,undefined,reuse):
          domains?.boxes?.has(lamp.i)?escapeWindow(s,n,lamp,shapes,bank,domains.boxes.get(lamp.i)):undefined;
        if(!w && largeWindows){
          const counts={largeWindow:true,bare:!gate};
          w=receiverWindow(s,n,lamp,gate,shapes,bank,counts);
          for(const key of ['convexSupportOperands','convexGroups','convexConstraintIds','endpointRules','maskProofs','maskExclusions','baseExclusions','contourStates','contourEndpointSigns'])if(counts[key])work[key]=(work[key]??0)+counts[key];
          if(diagnostic)diagnostic.windowDecline=counts.windowDecline??'extended chart';
          if(w){work.extendedWindowTerms=(work.extendedWindowTerms??0)+1;w.extended=true;if(!gate && w.convex)w.enclosures=domains?.boxes?.get(lamp.i);}
        }
        let round=foundation?.overrides?.get(key)?.w.round;
        if(gate && !w?.escape && !round){
          const before=performance.now();
          round=prepareRoundAperture(s,n,lamp,gate,shapes,work);
          work.roundSetupMs=(work.roundSetupMs??0)+performance.now()-before;
        }
        if(!w){
          // Keep a certified part of a source even when the side has no
          // complete window. Outside the patch use the original drawing.
          if(round){
            const partial={...emptyWindow(s,n,lamp),round},data=packWindow(partial,medium);
            overrides.set(key,{w:partial,data,j});bytes+=data.byteLength;
          }
          if(diagnostic)work.receiverWindowDeclines.push({id:s.i,side,j,reason:diagnostic.windowDecline??(gate?'chart':'escape')});
          continue;
        }
        if(round || w.round)w={...w,round};
        const mediumKey=medium.map(m=>m.base+'/'+m.index).join(',');
        const shared=w===old?.w;
        if(!shared)work.receiverArcMs=(work.receiverArcMs??0)+(w.arcMs??0);
        if(!shared)work.receiverContourMs=(work.receiverContourMs??0)+(w.contourMs??0);
        const data=shared && old.mediumKey===mediumKey?old.data:packWindow(w,medium);
        if(shared)work.reusedWindowGeometry=(work.reusedWindowGeometry??0)+1;
        terms.set(key,{w,data,j,mediumKey,inputs:reuse.inputs});bytes+=data.byteLength;
      }
    }
  }
  work.roundPartialWindows=overrides.size;work.receiverWindowTerms=terms.size;work.receiverWindowBytes=bytes;work.receiverWindowMs=performance.now()-start;
  function install(store,term){
    let entries=sites.get(store);if(!entries)sites.set(store,entries=new Map());
    if(!entries.has(term)){
      let address=-1;
      if(term.w.edges.length || term.w.round){
        const at=store.intern(term.data);
        address=store.intern([[0,0,-1,0],[at,at,-1,term.j]]);
      }
      entries.set(term,address);
    }
    return entries.get(term);
  }
  const complete=new Map();
  for(const s of shapes)for(const side of [0,1]){
    if((!windowSurface(s) && !(largeWindows && s.r<0 && s.kind===0 && s.nd===1)) || s.emissionOnly)continue;
    const list=[];
    for(let j=0;j<layout.paths;j++){
      const at=4*(layout.base+j),fold=bank[at+1];
      if(fold>=0 && domains?.folded.has(bank[at]+'/'+fold))continue;
      const term=terms.get((s.i*layout.paths+j)*2+side);
      if(!term){list.length=0;break;}
      list.push(term);
    }
    if(list.length)complete.set(2*s.i+side,list);
  }
  work.receiverWindowSides=complete.size;
  const pages=new WeakMap();
  function publish(field){
    if(!terms.size)return;
    if(pages.has(field))return pages.get(field);
    const locations=new Map(),drawings=new Map(),partialDrawings=new Map(),partialPaths=new Map();
    function pageFor(bytes){
      const last=field.pages?.at(-1),used=(last?.store??field.store).data.byteLength;
      const end=(last?.offset??0)+used,cap=248*1024*1024;
      const start=used && used+bytes>cap?Math.ceil(end/4096)*4096:end;
      if(bytes>cap || start+bytes>limit)return;
      return materialPage(field,bytes);
    }
    for(const term of terms.values()){
      if(!term.w.edges.length && !term.w.round){locations.set(term,{address:-1,offset:0});continue;}
      const page=pageFor(term.data.byteLength+32);if(!page)continue;
      locations.set(term,{address:install(page.store,term),offset:page.offset});
    }
    const roundDrawings=new Map();
    for(const [key,term] of overrides){
      const page=pageFor(term.data.byteLength+32);if(!page)continue;
      const at=install(page.store,term);
      roundDrawings.set(key,[-2-at,-1,page.offset/4096 || -1,term.j]);
    }
    for(const [key,list] of complete){
      if(!list.every(t=>locations.has(t)))continue;
      const rows=[];
      for(const term of list){
        const {address,offset}=locations.get(term);
        if(address>=0)rows.push([-2-address,-1,offset/4096 || -1,term.j]);
      }
      const page=pageFor(16*rows.length);if(!page)continue;
      const start=rows.length?page.store.intern(rows):0;
      drawings.set(key,[rows.length,-9,start,page.offset/4096]);
    }
    // A missing path does not invalidate independent source terms on that
    // same side. Ordinary full-side consumers still see only complete rows.
    const bySide=new Map();
    for(const [id,term] of terms){
      const key=2*Math.floor(id/(2*layout.paths))+(id%2);
      if(drawings.has(key) || !locations.has(term))continue;
      if(!bySide.has(key))bySide.set(key,[]);
      bySide.get(key).push(term);
    }
    for(const [key,list] of bySide){
      const rows=[];
      for(const term of list){
        const {address,offset}=locations.get(term);
        if(address>=0)rows.push([-2-address,-1,offset/4096 || -1,term.j]);
      }
      const page=pageFor(16*rows.length);if(!page)continue;
      partialDrawings.set(key,[rows.length,-10,rows.length?page.store.intern(rows):0,page.offset/4096]);
      partialPaths.set(key,list.map(t=>t.j));
    }
    const result={locations,drawings,partialDrawings,partialPaths,roundDrawings};pages.set(field,result);return result;
  }
  const errors=new Map();
  for(const {w} of terms.values())for(const r of w.rules??[])if(r.polynomial)
    errors.set(w.lamp.i,Math.max(errors.get(w.lamp.i)??0,r.polynomial.bound));
  let innerShapes;
  function prepareSourceFamily(id,side,low,high,level=7){
    const s=shapes[id];
    if(!s || s.kind!==0 || s.nd!==1 || s.r || ![0,1].includes(side) || ![0,1].every(k=>0<=low[k] && low[k]<high[k] && high[k]<=1) ||
        !Number.isInteger(level) || level<0 || level>8)return;
    const start=performance.now(),U=minus(s.v[1],s.v[0]),V=minus(s.v[3],s.v[0]),n=times(s.n,side?-1:1);
    if(s.v[2].some((v,k)=>Math.abs(v-s.v[0][k]-U[k]-V[k])>1e-10))return;
    const v=square.map(([a,b])=>along(along(s.v[0],U,(a?high:low)[0]),V,(b?high:low)[1]));
    const patch={...s,v,vertices:v,c:times(plus(v[0],v[2]),.5)},sources=[],missing=[],counts={};
    // A rounded input needs the common authored tangent hull as its
    // outer bound. A rounded float32 plane alone may lie inside the body.
    if(shapes.some(s=>s.r<0 && !s.roundedBody))return;
    innerShapes??=shapes.map(innerRoundedHull);
    for(const [j,[id,fold,portal]] of paths.entries()){
      const lamp=shapes[id],gate=shapes[portal-1];
      if(fold===s.i || fold>=0 && domains?.folded.has(id+'/'+fold) ||
          !gate && fold<0 && domains?.boxes.get(id)?.some(b=>v.every(p=>enclosedPoint(b,p,n,s))))continue;
      if(fold>=0){missing.push(j);continue;}
      const operands={largeWindow:true,bare:!gate,enclosureOnly:true};
      const w=receiverWindow(patch,n,lamp,gate,shapes,bank,operands);
      const inner=receiverWindow(patch,n,lamp,gate,innerShapes,bank,{largeWindow:true,bare:!gate,enclosureOnly:true});
      const bound=encloseWindow(w,inner,level);
      if(!bound){missing.push(j);continue;}
      const tr=centroidTransmission(v,lamp,gate,media);
      sources.push({lamp:id,path:j,gate:gate?.i,...bound,transmission:tr,
        lowerRGB:tr.lower.map((x,k)=>x*s.mat[k]*bound.lower),upperRGB:tr.upper.map((x,k)=>x*s.mat[k]*bound.upper)});
      for(const [key,val] of Object.entries(bound.stats))counts[key]=(counts[key]??0)+val;
    }
    function evaluate(colors){
      const lower=[0,0,0],upper=[0,0,0];
      for(const term of sources){
        const rgb=colors.get(term.lamp);
        if(!rgb || rgb.length!==3 || !rgb.every(x=>Number.isFinite(x) && x>=0))throw RangeError('Expected finite positive source radiance');
        for(let k=0;k<3;k++){lower[k]+=rgb[k]*term.lowerRGB[k];upper[k]+=rgb[k]*term.upperRGB[k];}
      }
      return {lower,upper,complete:!missing.length};
    }
    return {sources,missing,evaluate,points:v,counts,setupMs:performance.now()-start};
  }
  // Restrict a family of exterior departures from a convex ball before
  // preparing the finite source integral. Its preimage may cross any
  // number of penumbra contours on the certified receiving rectangle.
  function prepareExitSources(ballId,p,d,pr,dr,level){
    const ball=shapes[ballId],proof={};
    if(!(ball?.r>0 && pr>=0 && dr>=0 && dr<1 && Math.abs(Math.hypot(...d)-1)<1e-12))return;
    // The caller supplies physical outward sphere exits. A packed contact
    // can move the touching plane to the authored tangent point.
    if(ball.contactLinks.some(l=>Math.abs(dot(l.direction,minus(p,l.q)))<=pr+1e-6))return;
    const beam=terminalBeam(shapes,p,d,pr,dr,[ball],Infinity,proof);
    if(beam.list.length!==1 || !beam.list[0].covers)return;
    const {s,side,it}=beam.list[0];
    for(const l of ball.contactLinks){
      const a=dot(l.direction,minus(p,l.q)),b=a+it.hi*dot(l.direction,d),err=pr+it.hi*dr+1e-6;
      if(Math.min(a,b)<=err && Math.max(a,b)>=-err)return;
    }
    if(s.kind!==0 || s.nd!==1 || s.r || side===null)return;
    const n=unit(s.n),den=dot(n,d),length=dot(n,minus(s.c,p))/den,q=along(p,d,length);
    const U=minus(s.v[1],s.v[0]),V=minus(s.v[3],s.v[0]),uu=dot(U,U),vv=dot(V,V),uv=dot(U,V),det=uu*vv-uv*uv;
    if(!(det>0))return;
    const dual=[times(along(times(U,vv),V,-uv),1/det),times(along(times(V,uu),U,-uv),1/det)];
    const depthError=Math.max(length-it.lo,it.hi-length),low=[],high=[];
    for(const a of dual){
      const value=dot(a,minus(q,s.v[0]));
      const error=(pr+it.hi*dr)*Math.hypot(...a)+depthError*Math.abs(dot(a,d))+1e-10;
      low.push(Math.max(0,value-error));high.push(Math.min(1,value+error));
    }
    const family=prepareSourceFamily(s.i,side,low,high,level);
    return family && {family,low,high,owner:s.i,side,length,proof};
  }
  const fractions=new Map();
  function receiverCeilings(current,values){
    const work={sides:0,terms:0,proofTests:0,sourceStrips:0,reused:0};
    for(const s of current){
      if(!s.orbitBasis || !s.surfaceUpper || s.emissionOnly)continue;
      const sides=[];
      for(const side of [0,1]){
        const terms=complete.get(2*s.i+side);if(!terms)continue;
        const basis=s.orbitBasis,base=basis.bases[side],knots=basis.knots[side],count=knots[1]*knots[3];
        if(!(base>=0 && count>0 && base+count<=current[0].coefficientRows))continue;
        const upper=[0,0,0];
        for(let j=0;j<count;j++)for(let k=0;k<3;k++)upper[k]=Math.max(upper[k],Math.abs(values[4*(base+j)+k]));
        for(let k=0;k<3;k++)upper[k]+=side?0:s.emission[k];
        for(const term of terms){
          const {w}=term,lamp=current[w.lamp.i];let fraction=fractions.get(term);
          if(fraction!==undefined)work.reused++;
          else{
            const U=minus(lamp.v[1],lamp.v[0]),V=minus(lamp.v[3],lamp.v[0]);
            const distance=Math.hypot(...s.lo.map((v,i)=>Math.max(0,v-lamp.hi[i]-1e-6,lamp.lo[i]-s.hi[i]-1e-6)));
            fraction=distance?Math.min(1,(Math.hypot(...cross(U,V))+1e-8)/(Math.PI*distance**2)):1;
            if(w.gate){
              if(shapes.every(h=>h.r>=0 || h.roundedBody)){
                innerShapes??=shapes.map(innerRoundedHull);
                const inner=receiverWindow(w.receiver,w.n,w.lamp,w.gate,innerShapes,bank,{largeWindow:true,enclosureOnly:true});
                const enclosure=inner && (!inner.edges.length || inner.convex) && encloseWindow(inner,inner,3);
                if(enclosure){
                  fraction=Math.min(fraction,enclosure.upper);
                  work.proofTests+=enclosure.stats.supportTests;work.sourceStrips+=enclosure.stats.strips;
                }
              }
            }else if(darkSource(w.receiver,w.n,lamp))fraction=0;
            fractions.set(term,fraction);
          }
          work.terms++;for(let k=0;k<3;k++)upper[k]+=fraction*lamp.emission[k]*s.mat[k];
        }
        sides[side]=upper.map(v=>v*(1+1e-8)+1e-10);work.sides++;
      }
      if(sides[0] && sides[1])s.surfaceUpper=s.surfaceUpper.map((v,k)=>Math.min(v,Math.max(sides[0][k],sides[1][k])));
    }
    return work;
  }
  return {terms,overrides,complete,signatures,topology,limit,bytes,errors:[...errors],install,publish,authoredHulls,prepareSourceFamily,prepareExitSources,receiverCeilings};
}
