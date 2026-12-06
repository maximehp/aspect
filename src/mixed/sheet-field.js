// Parallel rectangular surfaces have the same depth order on every line of
// a hemisphere. Coplanar delta materials cannot see one another after a
// reflection or a straight transmission. A terminal response on either side
// therefore closes the complete specular expression.
import {rectVertices} from '../sheet-geometry.js';
import {along,dot,minus,reflect,unit} from './region-geometry.js';
import {sheetIncidence,incidentTarget,packIncidence} from './sheet-incidence.js';
import {paneTransmission} from '../optical-operations.js';

export function sheetPacketLayout(shader){
  const paths=shader.match(/for\(var j=0;j<(\d+);j\+\+\)\{\s*let path=vec2i\(bank\[(\d+)\+j\]/);
  const media=shader.match(/fn segment\([^{}]*\)->Segment\{[^{}]*for\(var j=0;j<(\d+);j\+\+\)\{\s*let base=i32\(bank\[(\d+)\+j\]/);
  if(paths && media && shader.includes('struct Shape {') && shader.includes('fn bilinear(s:Shape'))
    return {paths:Number(paths[1]),base:Number(paths[2]),mediumCount:Number(media[1]),mediumBase:Number(media[2])};
}

const add=(a,b)=>a.map((x,k)=>x+b[k]);
const mul=(a,b)=>a.map((x,k)=>x*b[k]);
const black=()=>[0,0,0];
const includes=(r,x,y)=>x>=r[0] && x<=r[2] && y>=r[1] && y<=r[3];
const overlap=(a,b)=>a[0]<b[2] && b[0]<a[2] && a[1]<b[3] && b[1]<a[3];
const intersect=(a,b)=>[Math.max(a[0],b[0]),Math.max(a[1],b[1]),Math.min(a[2],b[2]),Math.min(a[3],b[3])];
function subtract(rect,mask){
  if(!overlap(rect,mask))return [rect];
  const [x,y,X,Y]=intersect(rect,mask),[l,b,r,t]=rect;
  return [[l,b,x,t],[X,b,r,t],[x,b,X,y],[x,Y,X,t]].filter(a=>a[0]<a[2] && a[1]<a[3]);
}
const between=(z,a,b)=>Math.min(a,b)<z && z<Math.max(a,b);
const delta=s=>s.kind===1 || s.kind===4;
// A source-coordinate endpoint of a window is affine in the corresponding
// receiver coordinate. Every lower endpoint must be below every upper one.
// Their linear inequalities give the complete support on the receiving face.
function support(receiver,light,mask){
  const domain=receiver.rect.slice(),edges=[{t:1,rect:light.rect},...mask];
  for(const a of edges)for(const b of edges)for(let k=0;k<2;k++){
    const slope=1/b.t-1/a.t,offset=b.rect[2+k]/b.t-a.rect[k]/a.t;
    if(slope===0){if(offset<=0)return;}
    else if(slope>0)domain[k+2]=Math.min(domain[k+2],offset/slope);
    else domain[k]=Math.max(domain[k],offset/slope);
  }
  if(domain[0]<domain[2] && domain[1]<domain[3])return domain;
}
function windows(receiver,light,gate,surfaces,visibility=false){
  const rz=receiver.z,lz=light.z,m=gate?.kind===1?gate:null;
  const z=m?2*m.z-lz:lz,dz=z-rz;
  if(!dz || (!visibility && (m?-light.sign:light.sign)*dz>=0))return [];
  if(gate && !((gate.z-rz)/dz>0 && (gate.z-rz)/dz<1))return [];
  const levels=new Map();
  function level(t){
    if(!levels.has(t))levels.set(t,{cuts:[]});
    return levels.get(t);
  }
  if(gate)level((gate.z-rz)/dz).gate=gate.rect;
  for(const b of surfaces){
    if(b===gate)continue;
    // The emitting face can block the approach to a mirror, and the
    // receiving wall can block the return from it.
    const t=(b.z-rz)/dz;
    if(t>0 && t<(m?(m.z-rz)/dz:1))level(t).cuts.push(b.rect);
    if(m){
      const u=(2*m.z-b.z-rz)/dz;
      if(u>(m.z-rz)/dz && u<1)level(u).cuts.push(b.rect);
    }
  }
  let products=[[]];
  for(const [t,{gate:aperture,cuts}] of levels){
    const hull=receiver.rect.map((v,k)=>v+(light.rect[k]-v)*t);
    let visible=[aperture?intersect(hull,aperture):hull].filter(a=>a[0]<a[2] && a[1]<a[3]);
    for(const cut of cuts)visible=visible.flatMap(r=>subtract(r,cut));
    if(!visible.length)return [];
    if(visible.length===1 && visible[0].every((v,i)=>v===hull[i]))continue;
    // A large Cartesian product belongs to the general material compiler.
    const next=[];
    for(const p of products)for(const rect of visible){
      const q=[...p,{t,rect}];if(support(receiver,light,q))next.push(q);
      if(next.length>4096)return null;
    }
    products=next;
  }
  return products.map(mask=>({z,light,gate,mask,domain:support(receiver,light,mask)}));
}
// Projected solid angle of a parallel rectangle, divided by pi. The two
// oriented edge pairs avoid subtracting full quadrants near a thin penumbra.
function fraction(q,z){
  if(q[0]>=q[2] || q[1]>=q[3])return 0;
  function edge(x,a,b){const h=Math.hypot(z,x);return x/h*Math.atan2((b-a)*h,h*h+a*b);}
  return Math.max(0,(edge(q[2],q[1],q[3])-edge(q[0],q[1],q[3])+edge(q[3],q[0],q[2])-edge(q[1],q[0],q[2]))/(2*Math.PI));
}
function span(box,p,d,end){
  let lo=0,hi=end;
  for(let k=0;k<3;k++){
    if(d[k]===0){if(p[k]<box.lo[k] || p[k]>box.hi[k])return 0;continue;}
    const a=(box.lo[k]-p[k])/d[k],b=(box.hi[k]-p[k])/d[k];
    lo=Math.max(lo,Math.min(a,b));hi=Math.min(hi,Math.max(a,b));
  }
  return Math.max(0,hi-lo);
}
// The mixed packet tessellates a scattering box into a partition of unity.
// In a tetrahedron its settled source has quadratic Bernstein controls at
// the vertices and edge pairs. Their hull bounds every point of the volume.
function boundedBoxSource(bank,at,half){
  const lo=[Infinity,Infinity,Infinity],hi=lo.map(x=>-x);
  const tree=bank[at+17],count=bank[at+16],diagonal=2*Math.hypot(...half);
  let donors=0;
  for(let j=0;j<count;j++){
    const site=bank[4*(tree+2*j+1)+3];
    if(site<0)continue;
    donors++;
    const direct=bank[4*site+3]>0;
    for(let k=0;k<3;k++){
      const values=Array.from({length:4},(_,i)=>bank[4*bank[4*(site+1+i)+3]+k]+(direct?bank[4*(site+5+i)+k]:0));
      const controls=values.slice();let pair=0;
      for(let a=0;a<3;a++)for(let b=a+1;b<4;b++){
        controls.push(.5*(values[a]+values[b]+(direct?bank[4*(site+9+pair)+k]:0)));pair++;
      }
      lo[k]=Math.min(lo[k],...controls);hi[k]=Math.max(hi[k],...controls);
    }
  }
  if(!donors || lo.some((v,k)=>!Number.isFinite(v+hi[k]) || (v<=0 && hi[k]!==0)))return;
  const source=lo.map((x,k)=>(x+hi[k])*.5*bank[at+12+k]);
  const error=lo.map((x,k)=>(hi[k]-x)*.5*bank[at+12+k]*-Math.expm1(-diagonal*bank[at+8+k]));
  if(Math.max(...error)>2**-15)return;
  return {source,lo,hi,error,donors};
}
export function prepareSheetField(shapes,bank,geo,layout,authored,previous,moved){
  if(!shapes.length || shapes.some(s=>s.r || ![0,1,4].includes(s.kind) || s.contactLinks.length || s.nd>1))return;
  const axis=shapes[0].n.findIndex(v=>Math.abs(v)===1);
  if(axis<0)return;
  const u=(axis+1)%3,v=(axis+2)%3,faces=[];
  for(const packed of shapes){
    let s=packed;
    const face=authored?.rectangles?.[s.i];
    if(face?.axisU && face?.axisV){
      const vertices=rectVertices(face);
      if(vertices.every((p,j)=>p.every((v,k)=>Math.fround(v)===packed.v[j][k]))){
        s={...packed,emissive:packed.emissive || Boolean(face.emission?.length),c:face.center.slice(),v:vertices,
          lo:face.center.map((_,k)=>Math.min(...vertices.map(p=>p[k]))),
          hi:face.center.map((_,k)=>Math.max(...vertices.map(p=>p[k])))};
      }
    }
    if(Math.abs(s.n[axis])!==1 || s.n.some((x,k)=>k!==axis && x!==0))return;
    const z=s.c[axis],rect=[s.lo[u],s.lo[v],s.hi[u],s.hi[v]];
    if(s.v.some((q,i)=>q[axis]!==z ||
       (q[u]!==rect[0] && q[u]!==rect[2]) || (q[v]!==rect[1] && q[v]!==rect[3]) ||
       (q[u]===s.v[(i+1)%4][u])===(q[v]===s.v[(i+1)%4][v])))return;
    faces.push({...s,z,rect,sign:s.n[axis],terms:[]});
  }
  const optics=faces.filter(delta);
  if(new Set(optics.map(s=>s.z)).size>1 || optics.some(s=>s.emissive || (s.kind===4 && !(s.mat[3]===1 || s.mat[3]>=1.01 && s.mat[3]<=2.5))))return;
  // Coplanar interiors with ambiguous ownership (including source masks)
  // stay with the contact-aware compiler.
  if(faces.some((s,i)=>faces.slice(0,i).some(a=>a.z===s.z && overlap(a.rect,s.rect))))return;
  const media=[];
  for(let i=0;i<layout.mediumCount;i++){
    const at=4*bank[4*(layout.mediumBase+i)],c=bank.slice(at,at+3),h=bank.slice(at+4,at+7);
    if(bank[at+3]>=0 || bank[at+11])return;
    let scatter;
    if(bank[at+16] || bank.slice(at+12,at+15).some(x=>x!==0)){
      if(layout.mediumCount!==1)return;
      scatter=boundedBoxSource(bank,at,h);if(!scatter)return;
    }
    media.push({scatter,lo:Array.from(c,(x,k)=>x-h[k]),hi:Array.from(c,(x,k)=>x+h[k]),sigma:Array.from(bank.slice(at+8,at+11))});
  }
  const sourcePlans={reused:0,built:0};
  for(const s of faces){
    if(delta(s) || !s.mat.slice(0,3).some(x=>x>0))continue;
    for(let j=0;j<layout.paths;j++){
      const at=4*(layout.base+j),light=faces[bank[at]],mirror=bank[at+1],pane=bank[at+2]-1;
      if(!light || !light.emissive || mirror>=0 && pane>=0)return;
      const gate=faces[mirror>=0?mirror:pane];
      // An untranslated path cannot meet an in-plane moved opaque sheet
      // except on the open segments between its physical endpoints.
      if(previous && light.i!==moved && s.i!==moved && gate?.i!==moved){
        const z=faces[moved].z,mid=gate?.z??light.z;
        if(!between(z,s.z,mid) && !between(z,mid,light.z)){
          const prior=previous.faces[s.i].terms.filter(t=>t.light.i===light.i && t.gate?.i===gate?.i);
          s.terms.push(...prior.map(t=>({...t,light,gate})));
          sourcePlans.reused++;continue;
        }
      }
      sourcePlans.built++;
      const terms=windows(s,light,gate,faces);if(!terms)return;
      s.terms.push(...terms);
    }
  }
  const ordered=faces.toSorted((a,b)=>a.z-b.z || a.i-b.i);
  for(const gate of optics){
    gate.incidence=sheetIncidence(gate,faces);
    if(gate.incidence)continue;
    gate.successors=[];
    for(const target of ordered.toSorted((a,b)=>Math.abs(a.z-gate.z)-Math.abs(b.z-gate.z) || a.i-b.i)){
      const visible=windows(gate,target,undefined,faces,true);
      if(!visible)return;
      gate.successors.push(...visible);
    }
  }
  function transmission(p,d,len){
    const depth=black();
    for(const b of media){const chord=span(b,p,d,len);b.sigma.forEach((x,k)=>depth[k]+=x*chord);}
    return depth.map(x=>Math.exp(-x));
  }
  const scatter=media[0]?.scatter;
  function segment(p,d,len,radiance){
    const T=transmission(p,d,len);
    return radiance.map((x,k)=>T[k]*x+(scatter?(1-T[k])*scatter.source[k]:0));
  }
  function miss(p,d){return scatter?segment(p,d,Infinity,black()):black();}
  function terminal(s,p,d){
    const side=Number(dot(s.n,d)>0),result=side?black():s.emission.slice();
    const g=44*s.i,base=4*geo[g+32];
    if(bank[base]<0)return result;
    const axes=[1,3].map((j,k)=>{
      const a=s.v[0],edge=minus(s.v[j],a),x=dot(minus(p,a),edge)/dot(edge,edge);
      const uv=4*(geo[g+33]+side)+2*k,start=bank[uv],n=bank[uv+1];
      let i=0;while(i+2<n && bank[4*(start+i+1)]<x)i++;
      return [i,Math.max(0,Math.min(1,(x-bank[4*(start+i)])/(bank[4*(start+i+1)]-bank[4*(start+i)]))),n];
    });
    const [[x,fx,n],[y,fy]]=axes;
    for(let j=0;j<2;j++)for(let i=0;i<2;i++){
      const at=4*(bank[base+side]+x+i+n*(y+j)),w=(i?fx:1-fx)*(j?fy:1-fy);
      for(let k=0;k<3;k++)result[k]+=w*bank[at+k];
    }
    for(const term of s.terms){
      const {light,gate,z}=term,h=z-s.z;
      if((side?-s.sign:s.sign)*h<=0)continue;
      if(term.domain.some((x,k)=>x!==s.rect[k] &&
        (k<2?p[k%2?v:u]<=x:p[k%2?v:u]>=x)))continue;
      let clip=light.rect;
      for(const {t,rect} of term.mask){
        const q=rect.map((a,k)=>a/t+(1-1/t)*p[k%2?v:u]);clip=intersect(clip,q);
      }
      const f=fraction(clip.map((a,k)=>a-p[k%2?v:u]),h);if(!f)continue;
      const q=light.c.slice();q[axis]=z;const line=minus(q,p),dist=Math.hypot(...line),ray=unit(line);
      let supply=light.emission;
      if(gate?.kind===1){
        const t=(gate.z-s.z)/ray[axis],end=along(p,ray,t);
        supply=mul(mul(supply,gate.mat),mul(transmission(p,ray,t),transmission(end,reflect(ray,gate.n),dist-t)));
      }else{
        supply=mul(supply,transmission(p,ray,dist));
        if(gate)supply=mul(supply,gate.mat).map(x=>x*paneTransmission(ray[axis],gate.mat[3]));
      }
      supply.forEach((x,k)=>result[k]+=s.mat[k]*f*x);
    }
    return result;
  }
  const reversed=faces.toSorted((a,b)=>b.z-a.z || a.i-b.i);
  function crossing(p,d){
    if(!d[axis])return;
    for(let k=0;k<ordered.length;k++){
      const s=(d[axis]>0?ordered:reversed)[k],t=(s.z-p[axis])/d[axis];
      if(t<=2e-6 || !includes(s.rect,p[u]+t*d[u],p[v]+t*d[v]))continue;
      const q=along(p,d,t);q[axis]=s.z;return {s,q,t};
    }
  }
  function outgoing(s,p,d){
    if(!delta(s))return terminal(s,p,d);
    function leg(ray){
      if(!ray[axis])return miss(p,ray);
      if(s.incidence){
        const chart=s.incidence[Number(ray[axis]>0)];
        let target=incidentTarget(chart,[p[u],p[v]],[ray[u]/ray[axis],ray[v]/ray[axis]]);
        if(target===undefined)target=chart.targets.find(b=>{
          const t=(b.z-s.z)/ray[axis];return includes(b.rect,p[u]+t*ray[u],p[v]+t*ray[v]);
        });
        if(!target)return miss(p,ray);
        const t=(target.z-s.z)/ray[axis],q=along(p,ray,t);q[axis]=target.z;
        return segment(p,ray,t,terminal(target,q,ray));
      }
      for(const {light,z,mask} of s.successors){
        const t=(z-s.z)/ray[axis];if(t<=2e-6)continue;
        const q=along(p,ray,t);q[axis]=z;
        if(!includes(light.rect,q[u],q[v]) || !mask.every(m=>includes(m.rect,
          p[u]+m.t*(q[u]-p[u]),p[v]+m.t*(q[v]-p[v]))))continue;
        return segment(p,ray,t,terminal(light,q,ray));
      }
      return miss(p,ray);
    }
    const reflected=leg(reflect(d,s.n));
    if(s.kind===1)return mul(reflected,s.mat);
    const T=paneTransmission(d[axis],s.mat[3]);
    return add(reflected.map(x=>x*(1-T)),mul(leg(d),s.mat).map(x=>x*T));
  }
  return {axis,u,v,faces,ordered,media,sourcePlans,read(p,d){
    d=unit(d);const h=crossing(p,d);
    return h?segment(p,d,h.t,outgoing(h.s,h.q,d)):miss(p,d);
  },surface(id,p,view){
    const s=faces[id];
    if(!s || Math.abs(p[axis]-s.z)>1e-6 || !includes(s.rect,p[u],p[v]))return;
    return outgoing(s,p,unit(view).map(x=>-x));
  }};
}

// Pack complete interaction functions, including their hidden sides. Addresses
// index vec4 rows. A preparation job writes either an affine aperture window
// in source coordinates or the material law over the incidence cosine.
export function packSheetField(field){
  const rows=[],jobs=[],indices=new Map(),windows=new Map();
  const put=(...v)=>{rows.push(v);return rows.length-1;};
  const {faces,media,ordered,axis}=field;
  put(axis,faces.length,0,0);put(0,media.length,0,0);
  for(const s of faces){put(...s.rect);put(s.z,s.sign,0,0);put(0,0,0,0);}
  const terms=(list,receiver)=>{
    const headers=list.map(t=>put(t.z,t.light.i,t.gate?.i??-1,0));
    for(const [i,{mask}] of list.entries()){
      const refs=put(mask.length,0,0,0);
      put(...list[i].domain);
      // Only an interior support boundary implies zero illuminated area.
      // A point on the edge of the receiving material can still be lit.
      if(receiver)rows[refs][2]=list[i].domain.reduce((bits,x,k)=>
        bits|(x!==receiver.rect[k]?1<<k:0),0);
      const ids=mask.map(m=>{
        const key=[m.t,...m.rect].join();
        if(!windows.has(key)){const at=put(...m.rect);put(m.t,0,0,0);windows.set(key,at);jobs.push([at,-1]);}
        return windows.get(key);
      });
      rows[refs][1]=rows.length;
      for(let k=0;k<ids.length;k+=4)put(...[0,1,2,3].map(j=>ids[k+j]??0));
      rows[headers[i]][3]=refs;
    }
    return headers[0]??0;
  };
  for(const s of faces){
    const f=2+3*s.i;
    rows[f+1][2]=terms(s.terms,s);rows[f+1][3]=s.terms.length;
    rows[f+2][0]=terms(s.successors??[]);rows[f+2][1]=s.successors?.length??0;
    if(s.incidence)rows[f+2][3]=packIncidence(s.incidence,put,rows);
    if(s.kind===4 && s.mat[3]!==1){
      let at=indices.get(s.mat[3]);
      if(at===undefined){
        at=put(s.mat[3],0,0,0);
        for(let j=0;j<=256;j++){put(0,0,0,0);jobs.push([at,j]);}
        indices.set(s.mat[3],at);
      }
      rows[f+2][2]=at;
    }
  }
  rows[0][2]=rows.length;
  for(const s of ordered)put(s.i,s.z,0,0);
  for(const s of faces.toSorted((a,b)=>b.z-a.z || a.i-b.i))put(s.i,s.z,0,0);
  rows[1][0]=rows.length;
  for(const b of media){put(...b.lo,0);put(...b.hi,0);put(...b.sigma,0);}
  if(media[0]?.scatter)rows[1][2]=put(...media[0].scatter.source,0);
  rows[0][3]=rows.length;for(const [at,j] of jobs)put(at,j,0,0);
  const data=new Float32Array(rows.flat());
  return {data,jobs:jobs.length,materialKnots:257*indices.size,affineWindows:windows.size,
    incidenceCharts:faces.reduce((n,s)=>n+(s.incidence?.length??0),0),sourceTerms:faces.reduce((n,s)=>n+s.terms.length,0),successorTerms:faces.reduce((n,s)=>n+(s.successors?.length??0),0)};
}
