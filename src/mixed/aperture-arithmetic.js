// Intern the interpolation histories of exposed finite-source vertices. A
// receiver patch names an ordered sum of closed polygons or open edges.
// Neighbouring patches share each unchanged piece, even when another slat
// changes elsewhere on the same aperture.
const caches=new WeakMap();
function compiler(store){
  const vertices=[null,null,null,null],points=new Map(),lines=new Map(),pieces=new Map();
  // Two exact expression indices fit in the 53-bit integer mantissa.
  const pair=(a,b)=>16777216*a+b;
  function point(v){
    if(v.corner!==undefined)return v.corner;
    if(v.recipe!==undefined)return v.recipe;
    const a=point(v.a),b=point(v.b);
    let line=v.support;
    if(typeof line!=='number'){
      const x=point(line.a),y=point(line.b),key=line.interval?-1-pair(x,y):pair(x,y);
      if(!lines.has(key))lines.set(key,~lines.size);line=lines.get(key);
    }
    const key=pair(a,b);let byLine=points.get(key);if(!byLine){byLine=new Map();points.set(key,byLine);}
    let id=byLine.get(line);
    if(id===undefined){
      id=vertices.length;if(id>=16777216)throw Error('Too many distinct finite-source vertices');
      vertices.push(line>=0?[line,a,b]:[v.support.interval?-2:-1,a,b,point(v.support.a),point(v.support.b)]);byLine.set(line,id);
    }
    v.recipe=id;return id;
  }
  function piece(poly,open,work,guarded,wedge=false,pairs=false){
    const baseLine=line=>typeof line==='number'?line:line?.b?baseLine(line.b.line):undefined;
    const sides=guarded?poly.map(v=>baseLine(v.line)):null;
    const ids=poly.map(point),key=pairs?'e/'+ids.join('/'):wedge?'w'+wedge+'/'+ids.join('/'):open?pair(ids[0],ids[1]):ids.join('/')+(sides?'|'+sides.join('/'):'');
    if(pieces.has(key))return pieces.get(key);
    const order=[],seen=new Set(),last=new Map();
    function visit(id){
      if(id<4 || seen.has(id))return;
      const v=vertices[id];
      for(let i=1;i<v.length;i++)visit(v[i]);
      for(let i=1;i<v.length;i++)last.set(v[i],order.length);
      order.push(id);seen.add(id);
    }
    for(const id of ids)visit(id);
    const edges=pairs?ids.length/2:ids.length-Number(Boolean(open)),stride=pairs?2:1;
    for(let i=0;i<edges;i++){last.set(ids[stride*i],order.length+i);last.set(ids[(stride*i+1)%ids.length],order.length+i);}
    const rows=[],slots=new Map(),free=[];let width=4;
    const read=id=>id<4?id:slots.get(id);
    for(let j=0;j<order.length;j++){
      const id=order[j],v=vertices[id],r=v.slice(1).map(read);
      for(let i=1;i<v.length;i++)if(v[i]>=4 && last.get(v[i])===j && slots.has(v[i])){
        free.push(slots.get(v[i]));slots.delete(v[i]);
      }
      const dest=free.length?free.pop():width++;slots.set(id,dest);
      if(width>64)return null;
      if(v[0]<0)rows.push([v[0]===-2?-7:-4,r[2],r[3],0]);
      rows.push([v[0]===-2?-8:v[0]<0?-5:v[0],r[0],r[1],dest]);
    }
    if(wedge){
      rows.push([wedge===2?-9:-6,read(ids[0]),read(ids[1]),read(ids[2])]);
    }else for(let i=0;i<edges;i++){
      let guard=0;
      if(sides){
        const [a,b,c]=[0,1,2].map(j=>sides[(i+j)%ids.length]);
        if(a!==undefined && b!==undefined && c!==undefined && a!==b && b!==c && c!==a){
          guard=-2-store.intern([[b,a,c,0]]);
        }
      }
      rows.push([-2,read(ids[stride*i]),read(ids[(stride*i+1)%ids.length]),guard]);
    }
    const address=store.references(rows);
    pieces.set(key,address);work.apertureArithmeticPieces=(work.apertureArithmeticPieces??0)+1;
    work.maxApertureRegisters=Math.max(work.maxApertureRegisters??0,width);
    return address;
  }
  return {piece,point};
}
export function interpolantCorner(store,v){
  if(!caches.has(store))caches.set(store,compiler(store));
  return caches.get(store).point(v);
}
export function interpolantProgram(store,v,work,edge){
  const program=caches.get(store);
  return edge?program.piece([edge.a,edge.b,v],false,work,false,edge.interval?2:true):program.piece([v,v],true,work,false);
}
// A visible interval has two *selected* endpoints. Each is either an
// original mask vertex or the intersection with one named opposing edge.
// Preserve the packet's interpolation history for both endpoints.
export function exposedRunProgram(store,intervals,work){
  if(!caches.has(store))caches.set(store,compiler(store));
  const vertices=intervals.flatMap(([a,b,first,last])=>[first,last].map(v=>v.side?{a,b,support:v.side}:v));
  return caches.get(store).piece(vertices,true,work,false,false,true);
}
export function apertureArithmetic(store,groups,work,guarded=false){
  if(!caches.has(store))caches.set(store,compiler(store));
  const {piece}=caches.get(store),terms=[],uses=new Map();let edges=0;
  for(const [poly,sign,open] of groups){
    if(poly.length<(open?2:3))continue;
    const address=piece(poly,open,work,guarded);if(address===null)return null;
    const count=poly.length-Number(Boolean(open));
    terms.push([address,sign,0,0]);edges+=count;
    const item=uses.get(address);
    if(item)item.saving+=count;else uses.set(address,{count,saving:0});
  }
  work.namedAperturePlans=(work.namedAperturePlans??0)+1;
  // Inclusion-exclusion can call the very same closed contour more than
  // once. Retain its scalar integral and still add it at every original
  // position, including adjacent additions with opposite signs.
  if(uses.size===terms.length)return {address:store.references(terms,-1,edges),edges};
  const slots=new Map(),rank=[...uses].filter(([,u])=>u.saving>0).sort((a,b)=>b[1].saving-a[1].saving).slice(0,4);
  for(const [address] of rank)slots.set(address,slots.size+1);
  const ready=new Set();let saved=0;
  for(const t of terms){
    const slot=slots.get(t[0]);if(!slot)continue;
    if(ready.has(t[0])){t[3]=slot;saved+=uses.get(t[0]).count;}
    else{t[2]=slot;ready.add(t[0]);}
  }
  work.sharedContourEdges=(work.sharedContourEdges??0)+saved;
  return {address:store.references(terms,-1,edges-saved),edges};
}

export const apertureArithmeticShader=`
fn arithmeticAccumulation(at:i32,l:Light,p:vec3f,n:vec3f,k:Kernel,test:i32,seed:f32,gain:f32)->f32{
  var points:array<vec2f,64>;points[0]=vec2f(-1,-1);points[1]=vec2f(1,-1);points[2]=vec2f(1,1);points[3]=vec2f(-1,1);
  var area=seed;var boundary=vec3f(0);var origin=vec2f(0);var direction=vec2f(0);
  for(var i=0;i<i32(expr[at].x);i++){
    var group=at+1+i/4;
    if(expr[at].w==4.){group=i32(expr[at+1+i/16][(i/4)%4]);}
    let address=i32(expr[group][i%4]);let op=vec4i(expr[address]);
    let a=points[op.y];let b=points[op.z];
    if(op.x== -2){
      if(test>=0){return dot(supportLine(test,l,p,n,k),vec3f(a,1));}
      var left=a;var right=b;
      if(op.w< -1){
        let e=vec3i(expr[-2-op.w].xyz);let axis=supportLine(e.x,l,p,n,k);
        let x=namedCorner(axis,supportLine(e.y,l,p,n,k));let y=namedCorner(axis,supportLine(e.z,l,p,n,k));
        if(any(abs(x-a)>vec2f(.000002))){left=x;}
        if(any(abs(y-b)>vec2f(.000002))){right=y;}
      }
      area+=gain*edge(l,p,k,left,right);continue;
    }
    if(op.x== -9){return duv(b-a,points[op.w]-a);}
    if(op.x== -6){let d=b-a;let line=vec3f(-d.y,d.x,duv(d,-a));return dot(line,vec3f(points[op.w],1));}
    if(op.x== -7){origin=a;direction=b-a;continue;}
    if(op.x== -8){
      let h=vec2f(duv(direction,a-origin),duv(direction,b-origin));
      var t=.5;if(h.x!=h.y){t=clamp(h.x/(h.x-h.y),0.,1.);}
      points[op.w]=mix(a,b,t);continue;
    }
    if(op.x== -4){let d=b-a;boundary=vec3f(-d.y,d.x,duv(d,-a));continue;}
    if(op.x>=0){boundary=supportLine(op.x,l,p,n,k);}
    let h=vec2f(dot(boundary,vec3f(a,1)),dot(boundary,vec3f(b,1)));
    var t=.5;if(h.x!=h.y){t=clamp(h.x/(h.x-h.y),0.,1.);}
    points[op.w]=mix(a,b,t);
  }
  return area;
}
fn arithmeticValue(at:i32,l:Light,p:vec3f,n:vec3f,k:Kernel,test:i32)->f32{
  return arithmeticAccumulation(at,l,p,n,k,test,0.,1.);
}
fn arithmeticPiece(at:i32,l:Light,p:vec3f,n:vec3f,k:Kernel)->f32{
  return arithmeticValue(at,l,p,n,k,-1);
}
fn arithmeticAperture(at:i32,l:Light,p:vec3f,n:vec3f,k:Kernel)->f32{
  var total=0.;var unblocked=0.;var saved:array<f32,4>;
  for(var i=0;i<i32(expr[at].x);i++){
    let address=i32(expr[at+1+i/4][i%4]);let term=vec4i(expr[address]);
    var area=0.;
    if(term.w>0){area=saved[term.w-1];}else{
      area=arithmeticPiece(term.x,l,p,n,k);if(term.z>0){saved[term.z-1]=area;}
    }
    if(i==0){unblocked=area;}total+=f32(term.y)*area;
  }
  return supportedFlux(total,unblocked)*k.amp/(2*pi);
}`;
