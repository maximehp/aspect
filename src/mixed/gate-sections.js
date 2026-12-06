// A rectangular gate parallel to its source cuts the source square along two
// pairs of coordinate lines. Its topology changes only when a gate edge
// projects through an edge of the source. Compile the complete cyclic vertex
// sequence for every ordering of these eight receiver-space event planes.
const square = [
  [-1, -1],
  [1, -1],
  [1, 1],
  [-1, 1],
];
const vector = (a, b) => a.map((x, k) => x - b[k]);
const axis = (a) => (a.filter((x) => x !== 0).length === 1 ? a.findIndex((x) => x !== 0) : -1);
export function compileGateSections(lamp, gate, put, data, receivers=[]) {
  const U = vector(lamp.v[1], lamp.v[0]),
    V = vector(lamp.v[3], lamp.v[0]);
  const u = axis(U),
    v = axis(V),
    w = axis(gate.n);
  if (u < 0 || v < 0 || w < 0 || new Set([u, v, w]).size !== 3 || axis(lamp.n) !== w) return -1;
  if (!lamp.v.every((p) => p[w] === lamp.c[w]) || !gate.v.every((p) => p[w] === gate.c[w])) return -1;
  const D = lamp.c[w] - gate.c[w],
    side = Math.sign(D);
  if (!D) return -1;
  const edge = [];
  for (let j = 0; j < 4; j++) {
    const p = gate.v[j],
      q = gate.v[(j + 1) % 4],
      moving = axis(vector(q, p));
    if (moving !== u && moving !== v) return -1;
    const dim = Number(moving === u),
      k = dim ? v : u,
      scale = (dim ? V[v] : U[u]) / 2;
    const inward = Math.sign((gate.c[k] - p[k]) / scale);
    if (!inward || Math.abs((gate.hi[k] - gate.lo[k]) / scale) < 0.001) return -1;
    const event = (x) => {
      const delta = p[k] - lamp.c[k] - scale * x,
        s = side * Math.sign(scale);
      const n = [0, 0, 0];
      n[w] = -delta * s;
      n[k] = -D * s;
      return [...n, (delta * gate.c[w] + p[k] * D) * s];
    };
    edge.push({ dim, inward, event, scale });
  }
  if (new Set(edge.map((e) => [e.dim, e.inward].join())).size !== 4) return -1;
  const header = put(w, gate.c[w], side, 0);
  function events(bounds){
    for(const e of edge) for(const x of bounds.slice(2*e.dim,2*e.dim+2))put(...e.event(x));
  }
  events([-1,1,-1,1]);
  const descriptors=put(-1,Math.abs(U[u])/2,Math.abs(V[v])/2,0);
  const entries=receivers.map(()=>put(-1,-1,0,0));
  if(entries.length)data[4*descriptors]=entries[0];
  const cache=new Map();
  for(const r of receivers){
    const k=axis(r.n);
    if(r.r || r.nd!==1 || (k!==u && k!==v) || r.lo[k]!==r.hi[k])continue;
    const dim=Number(k===v),scale=(dim?V[v]:U[u])/2;
    const limit=Math.fround((r.c[k]-lamp.c[k])/scale);
    if(!(limit>-.9999 && limit<.9999))continue;
    for(let side=0;side<2;side++){
      const bounds=[-1,1,-1,1];
      const upper=(1-2*side)*r.n[k]*scale<0;
      bounds[2*dim+Number(upper)]=limit;
      const key=bounds.join();
      let row=cache.get(key);
      if(row===undefined){row=put(...bounds);events(bounds);cache.set(key,row);}
      data[4*entries[r.i]+side]=row;
    }
  }
  function table(split) {
    const poly=square.flatMap((p,i)=>i!==split?[p]:[p,p.map((x,k)=>(x+square[(i+1)%4][k])/2)]);
    const steps=edge.map(e=>split>=0 && e.dim===split%2 ? 4 : 3);
    const size=steps.reduce((v,n)=>v*n,1), start=data.length/4;
    for(let index=0;index<size;index++) for(let rotation=0;rotation<poly.length;rotation++) {
      let digits=index, active=poly.map((_,i)=>poly[(i+rotation)%poly.length]);
      const words=edge.map(({dim,inward},j)=>{
        const digit=digits%steps[j];
        digits=Math.floor(digits/steps[j]);
        // Regions between consecutive knots share the same cyclic incidence.
        // Keep opposite gate sides ordered even in the same knot interval.
        const b=(steps[j]===4?[-2,-.5,.5,2]:[-2,0,2])[digit]-.1*inward;
        const d=active.map(p=>(p[dim]-b)*inward);
        if(d.every(x=>x>0))return -1;
        if(d.every(x=>x<0)){active=[];return -2;}
        const next=[],mask=d.reduce((m,x,i)=>m+(Number(x>0)<<i),0);
        for(let i=0;i<active.length;i++){
          const k=(i+1)%active.length;
          if(d[i]>0)next.push(active[i]);
          if(d[i]*d[k]<0)next.push(active[i].map((x,h)=>x+(active[k][h]-x)*d[i]/(d[i]-d[k])));
        }
        active=next;
        return mask;
      });
      put(...words);
    }
    return start;
  }
  data[header*4+3]=table(-1);
  const trees=put(0,0,0,0);
  data[4*descriptors+3]=trees;
  for(let e=0;e<4;e++)data[4*trees+e]=table(e);
  // The parity of the longitudinal direction for each gate edge.
  data[4*descriptors+1]=edge.reduce((mask,e,j)=>mask | (e.dim<<j),0);
  data[4*descriptors+2]=Math.max(Math.abs(U[u]),Math.abs(V[v]))/2;
  return header;
}
export function gateSectionShader(root) {
  return `
    fn preparedGate(l:Light,p:vec3f,gate:i32,path:i32,owner:i32,normal:vec3f,base:ptr<function,Poly>)->bool{
      let count=(*base).n;
      if(path<0 || count<4 || count>5){return false;}
      let h=i32(zones[i32(zones[${root}].z)+path].z);if(h<0){return false;}
      let hdr=zones[h];let depth=hdr.z*(hdr.y-p[i32(hdr.x)]);
      if(depth<.001){return false;}let desc=zones[h+9];
      let whole=array<vec2f,4>(vec2f(-1,-1),vec2f(1,-1),vec2f(1,1),vec2f(-1,1));
      var full=count==4;for(var i=0;i<4;i++){full=full && all((*base).p[i]==whole[i]);}
      var first=0;var events=h+1;var allowance=0.;var split= -1;var section=i32(hdr.w);var fraction=0.;
      if(!full){
        if(owner<0 || desc.x<0.){return false;}
        let side=i32(dot(normal,shapes[owner].normal.xyz)<0.);
        let at=i32(zones[i32(desc.x)+owner][side]);if(at<0){return false;}let box=zones[at];
        var codes:array<i32,5>;var extra= -1;
        for(var i=0;i<count;i++){let corner=(*base).p[i];
          let near=abs(corner.xxyy-box)<vec4f(.000008);
          if((near.x && near.y)||(near.z && near.w)){return false;}
          if((near.x||near.y) && (near.z||near.w)){codes[i]=select(i32(near.y),3-i32(near.y),near.w);}
          else{
            if(extra>=0 || !(near.x||near.y||near.z||near.w)){return false;}extra=i;
            codes[i]=4+select(select(3,1,near.y),select(2,0,near.z),near.z||near.w);
          }
        }
        if(count==4){
          first=codes[0];if(first>=4){return false;}
          for(var i=1;i<4;i++){if(codes[i]!=(first+i)%4){return false;}}
        }else{
          if(extra<0){for(var i=0;i<5;i++){if(codes[i]==codes[(i+1)%5]){extra=i;break;}}}
          if(extra<0){return false;}split=codes[(extra+4)%5];if(split<0 || split>=4){return false;}
          if(codes[extra]>=4 && codes[extra]!=4+split){return false;}
          for(var i=1;i<=4;i++){if(codes[(extra+i)%5]!=(split+i)%4){return false;}}
          first=(split+6-extra)%5;
          let dim=split%2;let lo=box[2*dim];let hi=box[2*dim+1];
          fraction=((*base).p[extra][dim]-lo)/(hi-lo);
          if(fraction< -.00001 || fraction>1.00001){return false;}
          section=i32(zones[i32(desc.w)][split]);
        }
        events=at+1;allowance=.000008*(1.+depth)*desc.z;
      }
      var idx=0;var place=1;let q=vec4f(p,1);
      for(var i=0;i<4;i++){
        let a=zones[events+2*i];let b=zones[events+1+2*i];let x=dot(a,q);let y=dot(b,q);
        let err=allowance+.00008*(1.+max(dot(abs(a),abs(q)),dot(abs(b),abs(q))));
        if(min(abs(x),abs(y))<=err){return false;}
        var rank=i32(x>0.)+i32(y>0.);var radix=3;
        if(split>=0 && ((i32(desc.y)>>u32(i))&1)==split%2){
          let z=mix(x,y,fraction);if(abs(z)<=err){return false;}rank+=i32(z>0.);radix=4;
        }
        idx+=place*rank;place*=radix;
      }
      let terms=vec4i(zones[section+idx*count+first]);let s=shapes[gate];
      let signH=sign(dot(s.normal.xyz,s.center.xyz-p));
      for(var j=0;j<4;j++){
        if(terms[j]== -1){continue;}if(terms[j]== -2){(*base).n=0;break;}
        let axis=cross(s.vertices[j].xyz-p,s.vertices[(j+1)%4].xyz-p)*signH;
        zoneCut(base,line(l,axis,p),65536u+u32(terms[j]));
      }
      return true;
    }`;
}
