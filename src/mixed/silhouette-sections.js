// Compile each convex support independently. Independent corner events share
// named operands. They need not be expanded into combinations of whole polygons.
import { crossing, distances } from './hull-variants.js';

const op = {constant:0, point:1, head:2, plane:3, distance:4, ratio:5, mix:6,
  negative:7, positive:8, nonnegative:9, and:10, or:11, choose:12, sum:13,
  multiple:14, empty:15, edge:16, finish:17, strict:18, unsafe:19};
const capacity=64;

function enclosure(a,b) {
  if(a===b)return a;
  const v=a.map(([x,y],k)=>[Math.min(x,b[k][0]),Math.max(y,b[k][1])]);
  v.support=(a.support??[]).flatMap(f=>{
    const g=b.support?.find(s=>s.line===f.line);
    return g?[{line:f.line,error:Math.max(f.error,g.error)}]:[];
  });
  return v;
}

export function compileSections(initial,offsets,tail,lineFor) {
  if(initial.length<3 || initial.length>15 || !tail.length)return null;
  const nodes=[], effects=[], names=new Map();
  function expression(code,args=[],immediate=0) {
    const key=[code,immediate,...args].join();
    if(names.has(key))return names.get(key);
    const id=nodes.length;nodes.push({code,args,immediate});names.set(key,id);return id;
  }
  function effect(code,args){effects.push(nodes.length);nodes.push({code,args,immediate:0});}
  const constant=n=>expression(op.constant,[],n),no=constant(0),yes=constant(1);
  const all=(a,b)=>a===no||b===no?no:a===yes||a===b?b:b===yes?a:expression(op.and,[a,b]);
  const any=(a,b)=>a===yes||b===yes?yes:a===no||a===b?b:b===no?a:expression(op.or,[a,b]);
  const choose=(q,a,b)=>a===b||q===yes?a:q===no?b:expression(op.choose,[q,a,b]);
  const sum=(a,b)=>a===no?b:b===no?a:expression(op.sum,[a,b]);
  const vector=(id,range)=>({id,range});
  function pick(test,a,b) {
    if(!b||test===yes||a.id===b.id)return a;
    if(test===no)return b;
    return vector(choose(test,a.id,b.id),enclosure(a.range,b.range));
  }
  const points=initial.map((r,i)=>vector(expression(op.point,[],i),r));
  let head=vector(expression(op.head),initial.reduce(enclosure));
  let edges=points.map((a,i)=>({a,b:points[(i+1)%points.length],present:yes}));
  let stages=0,tags=points.length;
  // Each block is independent of the previous polygon's absolute rotation.
  // Cap representation size on wide uncertain domains; the caller preserves
  // the original operator for all subsequent unsupported terms.
  for(const term of tail.slice(0,8)) {
    const line=lineFor(term);
    if(!line?.support || tags+edges.length>capacity || nodes.length>340)break;
    const plane=expression(op.plane,[],stages++),memo=new Map();
    function classify(v) {
      if(memo.has(v.id))return memo.get(v.id);
      const range=distances([v.range],line)[0],id=expression(op.distance,[plane,v.id]);
      const [lo,hi]=range;
      const negative=hi<0?yes:lo>=0?no:expression(op.negative,[id]);
      const positive=lo>0?yes:hi<=0?no:expression(op.positive,[id]);
      const keep=negative===no?yes:negative===yes?no:expression(op.nonnegative,[id]);
      const val={range,id,negative,positive,keep};memo.set(v.id,val);return val;
    }
    const next=[];let incoming=null,outgoing=null,entries=no,exits=no;
    for(const edge of edges) {
      const {a,b,present}=edge,da=classify(a),db=classify(b);
      const enter=all(present,all(da.negative,db.keep)),leave=all(present,all(da.keep,db.negative));
      if(enter===no && leave===no){
        if(da.keep!==no && db.keep!==no)next.push(edge);
        continue;
      }
      const cutStart=all(da.negative,db.positive),cutEnd=all(da.positive,db.negative);
      const crosses=any(cutStart,cutEnd);
      let split;
      if(crosses!==no){
        const t=expression(op.ratio,[da.id,db.id]);
        split=vector(expression(op.mix,[a.id,b.id,t],tags++),crossing(a.range,b.range,da.range,db.range,line));
        // The control tests the float32 product. Extremely small opposite
        // distances can round that product to zero.
        if(da.range[0]<=1e-17 && da.range[1]>=-1e-17 && db.range[0]<=1e-17 && db.range[1]>=-1e-17)
          effect(op.unsafe,[all(present,crosses),expression(op.strict,[da.id,db.id])]);
      }
      const retained=all(present,any(all(da.keep,db.keep),crosses));
      if(retained!==no)next.push({a:split?pick(cutStart,split,a):a,b:split?pick(cutEnd,split,b):b,present:retained});
      if(enter!==no){
        incoming=pick(enter,split?pick(cutStart,split,b):b,incoming);
        entries=sum(entries,enter);
      }
      if(leave!==no){
        outgoing=pick(leave,split?pick(cutEnd,split,a):a,outgoing);
        exits=sum(exits,leave);
      }
    }
    if(incoming && outgoing){
      // The geometric derivation is for convex supports. Detect a disconnected
      // numerical section before publishing its result.
      effect(op.multiple,[entries,exits]);
      head=pick(all(classify(head).negative,entries),incoming,head);
      next.push({a:outgoing,b:incoming,present:entries});
    }else if(incoming || outgoing)effect(op.multiple,[entries,exits]);
    if(next.filter(e=>e.present===yes).length<3)effect(op.empty,[next.reduce((n,e)=>sum(n,e.present),no)]);
    edges=next;
    if(!edges.length)break;
  }
  if(!stages)return null;
  for(const {a,b,present} of edges)effect(op.edge,[a.id,b.id,present]);
  effect(op.finish,[head.id]);
  const live=new Set(effects);
  for(let i=nodes.length-1;i>=0;i--)if(live.has(i))for(const arg of nodes[i].args)live.add(arg);
  const uses=new Uint16Array(nodes.length);
  for(const i of live)for(const arg of nodes[i].args)uses[arg]++;
  const regs=new Uint16Array(nodes.length),free=[],rows=[];let slots=0;
  for(let i=0;i<nodes.length;i++){
    if(!live.has(i))continue;
    const {code,args,immediate}=nodes[i],r=args.map(j=>regs[j]);
    for(const j of args)if(--uses[j]===0)free.push(regs[j]);
    const dst=uses[i]?(free.pop()??slots++):0;
    if(slots>capacity)return null;
    regs[i]=dst;
    rows.push([code+32*dst+2048*immediate,r[0]??0,r[1]??0,r[2]??0]);
  }
  return {rows,stages,n:initial.length,offsets,slots,tags};
}

export function storeSections(program,variant,put,data,cache,stats) {
  if(!program)return variant;
  const {rows,stages,n,offsets,slots}=program;
  const key=rows.join('/');
  let start=cache.get(key);
  if(start===undefined){
    start=data.length/4;cache.set(key,start);
    for(const row of rows)put(...row);
    stats.sectionRows=(stats.sectionRows??0)+rows.length;
    stats.sectionTapes=cache.size;
  }
  stats.sectionRegisters=Math.max(stats.sectionRegisters??0,slots);
  const head=put(n,stages,start,rows.length);put(...offsets);put(variant,0,0,0);
  return -2-head;
}

export function sectionShader(){
  return `
    var<private> sectionValues:array<vec4f,64>;var<private> sectionPoints:array<vec2f,64>;var<private> sectionNext:array<i32,64>;
    fn drawSections(start:i32,terms:i32,l:Light,p:vec3f,poly:ptr<function,Poly>)->i32{
      let h=vec4i(zones[start]);if((*poly).n!=h.x){return 0;}
      let rotation=i32(zones[start+1][polygonStart]);
      var n=0;
      for(var i=0;i<h.w;i++){
        let row=vec4i(zones[h.z+i]);let code=row.x%32;let dst=(row.x/32)%64;let imm=row.x/2048;
        let a=sectionValues[row.y];let b=sectionValues[row.z];let c=sectionValues[row.w];var v=vec4f(0);
        switch code{
          case 0:{v.x=f32(imm);}
          case 1:{v=vec4f((*poly).p[(imm+h.x-rotation)%h.x],f32(imm),0);}
          case 2:{v=vec4f((*poly).p[0],f32(rotation),0);}
          case 3:{
            let t=vec4i(zones[terms+imm]);var z:vec3f;
            if(t.x<0){let s=shapes[t.y];
              if(t.x== -1){z=line(l,s.normal.xyz*f32(t.z),s.center.xyz);}
              else{let e=-2-t.x;z=line(l,cross(s.vertices[e].xyz-p,s.vertices[(e+1)%4].xyz-p)*f32(t.z),p);}
            }else if(t.x==0){let f=bank[t.y];z=vec3f(-dot(f.xyz,l.u),-dot(f.xyz,l.v),f.w-dot(f.xyz,l.c));}
            else{z=line(l,cross(bank[t.x-1].xyz-p,bank[t.x].xyz-p)*f32(t.y),p);}
            v=vec4f(z,0);
          }
          case 4:{v.x=dot(a.xyz,vec3f(b.xy,1));}
          case 5:{v.x=a.x/(a.x-b.x);}
          case 6:{v=vec4f(mix(a.xy,b.xy,c.x),f32(imm),0);}
          case 7:{v.x=f32(a.x<0.);}
          case 8:{v.x=f32(a.x>0.);}
          case 9:{v.x=f32(a.x>=0.);}
          case 10:{v.x=f32(a.x!=0. && b.x!=0.);}
          case 11:{v.x=f32(a.x!=0. || b.x!=0.);}
          case 12:{v=select(c,b,a.x!=0.);}
          case 13:{v.x=a.x+b.x;}
          case 14:{if(a.x!=b.x || a.x>1.){return 0;}continue;}
          case 15:{if(a.x<3.){(*poly).n=0;return h.y;}continue;}
          case 16:{if(c.x!=0.){sectionPoints[i32(a.z)]=a.xy;sectionNext[i32(a.z)]=i32(b.z);n++;}continue;}
          case 17:{var link=i32(a.z);for(var j=0;j<n;j++){(*poly).p[j]=sectionPoints[link];link=sectionNext[link];}(*poly).n=n;return h.y;}
          case 18:{v.x=f32(a.x*b.x<0.);}
          case 19:{if(a.x!=0. && b.x==0.){return 0;}continue;}
          default:{return 0;}
        }
        sectionValues[dst]=v;
      }return 0;
    }`;
}
